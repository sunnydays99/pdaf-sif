!-------------------------------------------------------------------------------------------
!Copyright (c) 2013-2016 by Wolfgang Kurtz, Guowei He and Mukund Pondkule (Forschungszentrum Juelich GmbH)
!
!This file is part of TSMP-PDAF
!
!TSMP-PDAF is free software: you can redistribute it and/or modify
!it under the terms of the GNU Lesser General Public License as published by
!the Free Software Foundation, either version 3 of the License, or
!(at your option) any later version.
!
!TSMP-PDAF is distributed in the hope that it will be useful,
!but WITHOUT ANY WARRANTY; without even the implied warranty of
!MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!GNU LesserGeneral Public License for more details.
!
!You should have received a copy of the GNU Lesser General Public License
!along with TSMP-PDAF.  If not, see <http://www.gnu.org/licenses/>.
!-------------------------------------------------------------------------------------------
!
!
!-------------------------------------------------------------------------------------------
!enkf_clm_mod.F90: Module for CLM
!-------------------------------------------------------------------------------------------

module enkf_clm_mod

  use, intrinsic :: iso_c_binding, only: c_int, c_double, c_char
  use, intrinsic :: IEEE_ARITHMETIC, only: ieee_is_nan

! !USES:
  use shr_kind_mod    , only : r8 => shr_kind_r8, SHR_KIND_CL

! !ARGUMENTS:
    implicit none

    public

#if (defined CLMSA)
  integer :: COMM_model_clm
  integer :: clm_statevecsize
  integer :: clm_paramsize !hcp: Size of CLM parameter vector (f.e. LAI)
  integer :: clm_varsize
  integer :: clm_begg,clm_endg
  integer :: clm_begc,clm_endc
  integer :: clm_begp,clm_endp
  real(r8),allocatable :: clm_statevec(:)
  real(r8),allocatable :: clm_statevec_orig(:)
  integer,allocatable :: state_pdaf2clm_c_p(:)
  integer,allocatable :: state_pdaf2clm_j_p(:)
  integer,allocatable :: state_loc2clm_c_p(:)
  ! clm_paramarr: Contains LAI used in obs_op_pdaf for computing model
  ! LST in LST assimilation (clmupdate_T)
  real(r8),allocatable :: clm_paramarr(:)  !hcp CLM parameter vector (f.e. LAI)
  integer, allocatable :: state_clm2pdaf_p(:,:) !Index of column in hydraulic active state vector (nlevsoi,endc-begc+1)
  integer(c_int),bind(C,name="clmupdate_swc")     :: clmupdate_swc
  integer(c_int),bind(C,name="clmupdate_T")     :: clmupdate_T  ! by hcp
  integer(c_int),bind(C,name="clmupdate_texture") :: clmupdate_texture
  integer(c_int),bind(C,name="clmprint_swc")      :: clmprint_swc

  ! Yorck
  integer(c_int),bind(C,name="clmupdate_tws") :: clmupdate_tws
  integer(c_int),bind(C,name="exclude_greenland") :: exclude_greenland
  integer, dimension(1:5) :: clm_varsize_tws
  real(r8),bind(C,name="max_inc") :: max_inc
  integer(c_int),bind(C,name="TWS_smoother") :: TWS_smoother
  integer(c_int),bind(C,name="state_setup") :: state_setup
  integer(c_int),bind(C,name="set_zero_start") :: set_zero_start
  integer, allocatable :: num_layer(:)
  integer, allocatable :: num_layer_columns(:)
  integer :: num_hactiveg, num_hactivec

  integer, allocatable :: hactiveg_levels(:,:)     ! hydrological active filter for all levels (gridcell)
  integer, allocatable :: hactivec_levels(:,:)     ! hydrological active filter for all levels (column)
  integer, allocatable :: gridcell_state(:)

  logical :: first_cycle = .TRUE.
  logical :: use_omi_model = .FALSE.

  integer :: obs_type_update_swc = 0
  integer :: obs_type_update_tws = 0
  integer :: obs_type_update_T = 0
  integer :: obs_type_update_texture = 0

  !===========================================================================
  !  Annika: SIF DA additions 
  !===========================================================================
  integer(c_int), bind(C, name="clmupdate_sif") :: clmupdate_sif
  !< C-bound switch: 0 = no SIF state update
  !<                 1 = state: leafc + leafn, both updated independently
  !<                     (as in DART/CLM5, Huo, 2026)
  !<                 2 = state: leafc only; leafn is scaled with the realised
  !<                     leafc change (keeps the leaf C:N ratio of every patch)
  !< tlai is NOT updated: in CLM5-BGC it is diagnosed from leafc (SLA) every
  !< time step (CNVegStructUpdateMod), so a tlai update would be overwritten
  !< after one step and is inconsistent with leafc until then.
  !< Also add to enkfpf.par:  int clmupdate_sif = 0;
  !< Works alone (SIF-only DA) or together with clmupdate_tws=1 / clmupdate_swc=1.

  integer :: obs_type_update_sif = 0
  !< Runtime copy of clmupdate_sif, set at the start of each DA cycle.

  integer :: clm_varsize_sif = 0
  !< Total entries in the SIF state vector block = (n_sif_vars + 1) * num_sif_g
  !< (n_sif_vars updated variables + 1 observation equivalent)

  integer :: n_sif_vars = 0
  !< SIF state variables per gridcell: 2 (clmupdate_sif=1), 1 (clmupdate_sif=2)

  integer :: num_sif_g = 0
  !< Number of gridcells in the SIF block.
  !<   with clmupdate_tws=1: the TWS gridcells (hactiveg_levels(:,1)), same order
  !<   without TWS:          all gridcells with at least one active vegetated patch
  integer, allocatable :: sif_gridcells(:)   !< (1:num_sif_g) gridcell index g
  integer, allocatable :: sif_idx_of_g(:)    !< (begg:endg) position in sif_gridcells, 0 = not in SIF block

  integer :: clm_sif_offset = 0
  !< Index of the first SIF entry in clm_statevec.
  !< = clm_statevecsize before define_clm_statevec_sif is called.

  ! Per-gridcell increment arrays filled by clm_update_sif and read by
  ! print_inc_clm. Indexed (begg:endg). Allocated in define_clm_statevec_sif,
  ! filled (posterior - prior) in clm_update_sif, reset each DA cycle.
  real(r8), allocatable :: leafc_inc_g(:)  !< gridcell-avg leafc increment [gC/m2]
  real(r8), allocatable :: leafn_inc_g(:)  !< gridcell-avg leafn increment [gN/m2]

  ! Limits for the SIF update (separate from max_inc of the TWS update):
  real(r8) :: max_inc_sif = 0.5_r8    !< max. relative change per DA cycle (0.5 = +-50 %)
  real(r8), parameter :: leafc_max_sif = 538.31_r8  !< upper bound leafc [gC/m2] (as in Huo, 2026)
  real(r8), parameter :: leafn_max_sif =  22.0_r8   !< upper bound leafn [gN/m2] (as in Huo, 2026)

  ! SIF observation equivalent in the state vector (like SIFESCN in DART, 'NO_COPY_BACK'):
  ! one value per SIF gridcell = instantaneous gridcell-mean SIFESCN of the last model
  ! time step before the analysis (choose the DA time close to the satellite overpass),
  ! appended after leafc/leafn. Each ensemble member contributes its own SIF, so the
  ! observation operator sees the ensemble spread. Not part of the local analysis
  ! state (dim_l) and never written back to CLM.
  real(r8), parameter :: spval_sif = 1.e36_r8      !< same as clm_varcon spval
  integer :: clm_sif_obs_offset = 0                 !< index before the first SIF obs-equivalent entry
  real(r8), allocatable :: sif_obs_eq_g(:,:)       !< (begg:endg, n_sif_slots) SIF obs equivalent of this
                                                    !< member, spval where none (used for QC)

  ! ---- Sampling of the model SIF (enkf.par, section [CLM])
  integer(c_int), bind(C, name="clmsif_mode")       :: clmsif_mode
  !< 0 = instantaneous: SIFESCN is buffered per UTC hour (clmsif_hour_first ..
  !<     clmsif_hour_last) during the day; each observation is compared with the
  !<     model value of its own hour (variable obs_hour in the obs file), so the
  !<     analysis can happen once per day after the last overpass (asynchronous EnKF).
  !< 1 = window mean: SIFESCN, leafc and leafn are averaged over all time steps since
  !<     the last SIF analysis (analogous to TWS_smoother=1); the increment of the
  !<     mean is applied to the current leaf pools. The window length is set by the
  !<     time between SIF observation files (e.g. 3, 8 or 16 days).
  integer(c_int), bind(C, name="clmsif_hour_first") :: clmsif_hour_first  !< first buffered UTC hour (mode 0)
  integer(c_int), bind(C, name="clmsif_hour_last")  :: clmsif_hour_last   !< last buffered UTC hour (mode 0)

  integer :: clmupdate_sif_par = -1   !< CLM:update_sif from enkf.par; kept when OMI switches obs types
  integer :: n_sif_slots = 1          !< obs-equivalent values per gridcell: no. of hours (mode 0) or 1 (mode 1)
  logical :: sif_acc_on = .false.     !< accumulate model SIF every time step (set in sif_acc_init)

  ! Accumulators, filled every model time step by sif_accumulate, indexed (begg:endg)
  real(r8), allocatable :: sif_acc_sum(:,:)    !< (begg:endg, n_sif_slots) sum of gridcell-mean SIFESCN
  integer,  allocatable :: sif_acc_cnt(:,:)    !< (begg:endg, n_sif_slots) number of summed time steps
  real(r8), allocatable :: leafc_acc_sum(:)    !< (begg:endg) sum of gridcell-mean leafc (mode 1)
  real(r8), allocatable :: leafn_acc_sum(:)    !< (begg:endg) sum of gridcell-mean leafn (mode 1)
  integer,  allocatable :: leaf_acc_cnt(:)     !< (begg:endg) number of summed time steps (mode 1)
  integer :: sif_acc_day = -1                  !< mode 0: date (yyyymmdd) the hourly buffer belongs to

  ! Within the SIF block (size = n_sif_vars*num_sif_g):
  !   positions             1 ..   num_sif_g = gridcell-average leafc [gC/m2]
  !   positions num_sif_g + 1 .. 2*num_sif_g = gridcell-average leafn [gN/m2]
  !                                            (only for clmupdate_sif=1)
  !
  ! Why leafc and leafn?
  !   FSIF = f(APAR, fyield, escape_frac); APAR depends on LAI, which CLM5-BGC
  !   diagnoses from leafc at every time step, so a leafc update reaches LAI and
  !   SIF from the next step on. leafn controls the leaf C:N ratio and, through
  !   LUNA, Vcmax. Only prognostic restart variables are updated, as in DART/CLM5:
  !   Huo, X. (2026). Single and multiple observation type (LAI, SIF, and SWE)
  !   data assimilation in the western U.S.: CLM5 [Computer software]. Zenodo.
  !   https://doi.org/10.5281/zenodo.20059090 (updates leafc and leafn; SIF and
  !   LAI are only used for the observation operator and not written back).
  !===========================================================================

#endif
  integer(c_int),bind(C,name="clmprint_et")       :: clmprint_et
  integer(c_int),bind(C,name="clmprint_inc")       :: clmprint_inc
  integer(c_int),bind(C,name="clmstatevec_allcol")       :: clmstatevec_allcol
  integer(c_int),bind(C,name="clmstatevec_colmean")       :: clmstatevec_colmean
  integer(c_int),bind(C,name="clmstatevec_only_active")  :: clmstatevec_only_active
  integer(c_int),bind(C,name="clmstatevec_max_layer")  :: clmstatevec_max_layer
  integer(c_int),bind(C,name="clmt_printensemble")       :: clmt_printensemble
  integer(c_int),bind(C,name="clmwatmin_switch")         :: clmwatmin_switch
  integer(c_int),bind(C,name="clmswc_mask_snow")            :: clmswc_mask_snow
  real(c_double),bind(C,name="clmcrns_bd")      :: clmcrns_bd

  integer  :: nstep     ! time step index
  real(r8) :: dtime     ! time step increment (sec)
  integer  :: ier       ! error code

  character(kind=c_char),dimension(100),bind(C,name="outdir"),target :: outdir

  logical  :: log_print    ! true=> print diagnostics
  real(r8) :: eccf         ! earth orbit eccentricity factor
  logical  :: mpi_running  ! true => MPI is initialized
  integer  :: mpicom_glob  ! MPI communicator

  character(len=SHR_KIND_CL) :: nlfilename = " "
  integer :: ierror, lengths_of_types, i
  logical :: flag
  integer(c_int),bind(C,name="clmprefixlen") :: clmprefixlen
  integer :: COMM_couple_clm    ! CLM-version of COMM_couple
                                ! (currently not used for eclm)
  logical :: newgridcell        !only eclm

  contains

#if defined CLMSA
  subroutine define_clm_statevec(mype)
    use decompMod , only : get_proc_bounds
    use clm_varpar   , only : nlevsoi
    use clm_varcon, only: set_averaging_to_zero
    use PDAF_interfaces_module, only: PDAF_reset_dim_p

    implicit none

    integer,intent(in) :: mype

    integer :: begp, endp   ! per-proc beginning and ending pft indices
    integer :: begc, endc   ! per-proc beginning and ending column indices
    integer :: begl, endl   ! per-proc beginning and ending landunit indices
    integer :: begg, endg   ! per-proc gridcell ending gridcell indices


    call get_proc_bounds(begg, endg, begl, endl, begc, endc, begp, endp)

#ifdef PDAF_DEBUG
    WRITE(*,"(a,i5,a,i10,a,i10,a,i10,a,i10,a,i10,a,i10,a,i10,a,i10,a)") &
      "TSMP-PDAF mype(w)=", mype, " define_clm_statevec, CLM5-bounds (g,l,c,p)----",&
      begg,",",endg,",",begl,",",endl,",",begc,",",endc,",",begp,",",endp," -------"
#endif

    clm_begg     = begg
    clm_endg     = endg
    clm_begc     = begc
    clm_endc     = endc
    clm_begp     = begp
    clm_endp     = endp

    clm_statevecsize = 0
    clm_varsize      = 0

    !=========================================================================
    ! set obs_type_update_sif alongside existing update variables
    !=========================================================================
    obs_type_update_swc     = clmupdate_swc
    obs_type_update_tws     = clmupdate_tws
    obs_type_update_T       = clmupdate_T
    obs_type_update_texture = clmupdate_texture
    obs_type_update_sif     = clmupdate_sif   ! <-- Annika SIF addition

    ! soil water content observations - case 1
    if(clmupdate_swc==1) then
      call define_clm_statevec_swc(mype)
    end if

    ! soil water content observations - case 2
    if(clmupdate_swc==2) then
      error stop "Not implemented: clmupdate_swc.eq.2"
    end if

    ! texture observations - case 1
    if(clmupdate_texture==1) then
      clm_statevecsize = clm_statevecsize + 2*((endg-begg+1)*nlevsoi)
    end if

    ! texture observations - case 2
    if(clmupdate_texture==2) then
      clm_statevecsize = clm_statevecsize + 3*((endg-begg+1)*nlevsoi)
    end if

    !hcp LST DA
    if(clmupdate_T==1) then
      error stop "Not implemented: clmupdate_T.eq.1"
    end if
    !end hcp

    ! TWS observations
    if (clmupdate_tws==1) then
      call define_clm_statevec_tws(mype)
    end if

    !=========================================================================
    ! call SIF state vector definition AFTER TWS
    ! (SIF reuses hactiveg_levels built by define_clm_statevec_tws)
    !=========================================================================
    if (clmupdate_sif/=0) then
      call define_clm_statevec_sif(mype)
    end if

    ! reset PDAF dimensions for multivariate assimilation
    if (.not. first_cycle) then
        call PDAF_reset_dim_p(clm_statevecsize,ierror)
    end if

    if (first_cycle) then
      if (set_zero_start/=0) then
        set_averaging_to_zero = set_zero_start
      end if
    end if

    first_cycle = .FALSE.

#ifdef PDAF_DEBUG
    WRITE(*, '(a,x,a,i5,x,a,i10)') "TSMP-PDAF-debug", "mype(w)=", mype, &
        "define_clm_statevec: clm_statevecsize=", clm_statevecsize
#endif

    !=========================================================================
    ! extend clm_statevec and clm_statevec_orig allocation to
    ! include clmupdate_sif
    !=========================================================================
    IF (allocated(clm_statevec)) deallocate(clm_statevec)
    if ((clmupdate_swc/=0) .or. (clmupdate_T/=0) .or. &
        (clmupdate_texture/=0) .or. (clmupdate_tws/=0) .or. &
        (clmupdate_sif/=0)) then
      allocate(clm_statevec(clm_statevecsize))
    end if

    IF (allocated(clm_statevec_orig)) deallocate(clm_statevec_orig)
    if ( (clmupdate_swc/=0 .and. clmstatevec_colmean/=0) .or. &
          clmupdate_tws/=0 .or. clmupdate_sif/=0 ) then
      allocate(clm_statevec_orig(clm_statevecsize))
    end if

    if (allocated(clm_paramarr)) deallocate(clm_paramarr)
    if ((clmupdate_T/=0)) then
      error stop "Not implemented clmupdate_T.NE.0"
    end if

    if (allocated(gridcell_state)) deallocate(gridcell_state)
    allocate(gridcell_state(clm_statevecsize))

  end subroutine define_clm_statevec


  subroutine define_clm_statevec_swc(mype)
    use decompMod , only : get_proc_bounds
    use clm_varpar   , only : nlevsoi
    use clm_varcon , only : ispval
    use ColumnType , only : col

    implicit none

    integer,intent(in) :: mype

    integer :: i
    integer :: c
    integer :: g
    integer :: cc

    integer :: begp, endp
    integer :: begc, endc
    integer :: begl, endl
    integer :: begg, endg

    call get_proc_bounds(begg, endg, begl, endl, begc, endc, begp, endp)

#ifdef PDAF_DEBUG
    WRITE(*,"(a,i5,a,i10,a,i10,a,i10,a,i10,a,i10,a,i10,a,i10,a,i10,a)") &
      "TSMP-PDAF mype(w)=", mype, " define_clm_statevec, CLM5-bounds (g,l,c,p)----",&
      begg,",",endg,",",begl,",",endl,",",begc,",",endc,",",begp,",",endp," -------"
#endif

    clm_begg     = begg
    clm_endg     = endg
    clm_begc     = begc
    clm_endc     = endc
    clm_begp     = begp
    clm_endp     = endp

    IF (allocated(state_clm2pdaf_p)) deallocate(state_clm2pdaf_p)
    allocate(state_clm2pdaf_p(begc:endc,nlevsoi))
    do i=1,nlevsoi
      do c=clm_begc,clm_endc
        state_clm2pdaf_p(c,i) = ispval
      end do
    end do

    if(clmstatevec_allcol==1) then

      if(clmstatevec_only_active == 1) then

        cc = 0

        do i=1,nlevsoi
          if(i<=clmstatevec_max_layer) then
            do c=clm_begc,clm_endc
              if(col%hydrologically_active(c) .and. i<=col%nbedrock(c)) then
                cc = cc + 1
                state_clm2pdaf_p(c,i) = cc
              end if
            end do
          end if
        end do

      else

        do i=1,nlevsoi
          do c=clm_begc,clm_endc
            state_clm2pdaf_p(c,i) = (c - clm_begc + 1) + (i - 1)*(clm_endc - clm_begc + 1)
          end do
        end do

      end if

    else

      if(clmstatevec_only_active==1) then

        cc = 0

        do i=1,nlevsoi
          if(i<=clmstatevec_max_layer) then

            do g=clm_begg,clm_endg

              newgridcell = .true.

              do c=clm_begc,clm_endc
                if(col%gridcell(c) == g) then
                  if(col%hydrologically_active(c) .and. i<=col%nbedrock(c)) then
                    if(newgridcell) then
                      cc = cc + 1
                      newgridcell = .false.
                    end if
                    state_clm2pdaf_p(c,i) = cc
                  end if
                end if
              end do

            end do
          end if
        end do
      else
        do i=1,nlevsoi
          do c=clm_begc,clm_endc
            state_clm2pdaf_p(c,i) = (col%gridcell(c) - clm_begg + 1) + (i - 1)*(clm_endg - clm_begg + 1)
          end do
        end do
      end if

    end if

    if(clmstatevec_only_active==1) then
      clm_varsize      =  cc
      clm_statevecsize =  cc
    else
      if(clmstatevec_allcol==1) then
        clm_varsize      =  (endc-begc+1) * nlevsoi
        clm_statevecsize =  (endc-begc+1) * nlevsoi
      else
        clm_varsize      =  (endg-begg+1) * nlevsoi
        clm_statevecsize =  (endg-begg+1) * nlevsoi
      end if
    end if

    IF (allocated(state_pdaf2clm_c_p)) deallocate(state_pdaf2clm_c_p)
    allocate(state_pdaf2clm_c_p(clm_statevecsize))
    IF (allocated(state_pdaf2clm_j_p)) deallocate(state_pdaf2clm_j_p)
    allocate(state_pdaf2clm_j_p(clm_statevecsize))

    do cc=1,clm_statevecsize
      state_pdaf2clm_c_p(cc) = ispval
      state_pdaf2clm_j_p(cc) = ispval
    end do

    do cc=1,clm_statevecsize

      lay: do i=1,nlevsoi
        do c=clm_begc,clm_endc
          if (state_clm2pdaf_p(c,i) == cc) then
            state_pdaf2clm_c_p(cc) = c
            state_pdaf2clm_j_p(cc) = i
            exit lay
          end if
        end do
      end do lay

#ifdef PDAF_DEBUG
      if(state_pdaf2clm_c_p(cc) == ispval) then
        write(*,*) 'cc: ', cc
        error stop "state_pdaf2clm_c_p not set at cc"
      end if
      if(state_pdaf2clm_j_p(cc) == ispval) then
        write(*,*) 'cc: ', cc
        error stop "state_pdaf2clm_j_p not set at cc"
      end if
#endif
    end do

  end subroutine define_clm_statevec_swc


  !> @author Yorck Ewerdwalbesloh, Anne Springer
  !> @date 29.10.2025
  !> @brief define the state vector for TWS assimilation
  subroutine define_clm_statevec_tws(mype)
    use shr_kind_mod, only: r8 => shr_kind_r8
    use decompMod , only : get_proc_bounds
    use clm_varpar   , only : nlevsoi
    use ColumnType , only : col
    use PatchType, only: patch
    use GridcellType, only: grc

    implicit none

    integer,intent(in) :: mype

    integer :: i, j, c, g, cc, fa, fg

    integer :: begp, endp
    integer :: begc, endc
    integer :: begl, endl
    integer :: begg, endg

    logical, allocatable :: found(:)

    real(r8), pointer :: lon(:)
    real(r8), pointer :: lat(:)

    lon   => grc%londeg
    lat   => grc%latdeg

    call get_proc_bounds(begg, endg, begl, endl, begc, endc, begp, endp)

#ifdef PDAF_DEBUG
    WRITE(*,"(a,i5,a,i10,a,i10,a,i10,a,i10,a,i10,a,i10,a,i10,a,i10,a)") &
      "TSMP-PDAF mype(w)=", mype, " define_clm_statevec, CLM5-bounds (g,l,c,p)----",&
      begg,",",endg,",",begl,",",endl,",",begc,",",endc,",",begp,",",endp," -------"
#endif

    clm_begg = begg
    clm_endg = endg
    clm_begc = begc
    clm_endc = endc
    clm_begp = begp
    clm_endp = endp

    num_hactiveg = 0
    num_hactivec = 0

    if (allocated(found)) deallocate(found)
    allocate(found(clm_begg:clm_endg))
    found(clm_begg:clm_endg) = .false.

    if (allocated(num_layer)) deallocate(num_layer)
    allocate(num_layer(1:nlevsoi))
    num_layer(1:nlevsoi) = 0

    if (allocated(num_layer_columns)) deallocate(num_layer_columns)
    allocate(num_layer_columns(1:nlevsoi))
    num_layer_columns(1:nlevsoi) = 0

    do c = clm_begc, clm_endc

      g = col%gridcell(c)

      if ((exclude_greenland==0) .or. &
          (.not.(lon(g)<330 .and. lon(g)>180 .and. lat(g)>55))) then

        if (col%hydrologically_active(c)) then

          if (.not. found(g)) then

            found(g) = .true.

            do j = 1,nlevsoi
              if (j<=col%nbedrock(c)) then
                num_layer(j) = num_layer(j) + 1
              end if
            end do

            num_hactiveg = num_hactiveg + 1

          end if

          do j = 1,nlevsoi
            if (j<=col%nbedrock(c)) then
              num_layer_columns(j) = num_layer_columns(j) + 1
            end if
          end do

          num_hactivec = num_hactivec + 1

        end if
      end if
    end do

    if (allocated(hactiveg_levels)) deallocate(hactiveg_levels)
    if (allocated(hactivec_levels)) deallocate(hactivec_levels)
    allocate(hactiveg_levels(1:num_hactiveg,1:nlevsoi))
    allocate(hactivec_levels(1:num_hactivec,1:nlevsoi))

    do j = 1,nlevsoi

      found(clm_begg:clm_endg) = .false.
      fa = 0
      fg = 0

      do c = clm_begc, clm_endc
        g = col%gridcell(c)

        if ((exclude_greenland==0) .or. (.not.(lon(g)<330 .and. lon(g)>180 .and. lat(g)>55))) then

          if (col%hydrologically_active(c)) then

            if (.not. found(g)) then

              found(g) = .true.

              if (j<=col%nbedrock(c)) then
                fg = fg+1
                hactiveg_levels(fg,j) = g
              end if

            end if

            if (j<=col%nbedrock(c)) then
              fa = fa + 1
              hactivec_levels(fa,j) = c
            end if

          end if

        end if

      end do
    end do

    if (allocated(found)) deallocate(found)

    clm_varsize_tws(:) = 0
    clm_statevecsize = 0

    select case (state_setup)
    case(0)

      do j = 1,nlevsoi
        clm_varsize_tws(1) = clm_varsize_tws(1) + num_layer(j)
        clm_statevecsize = clm_statevecsize + num_layer(j)
        clm_varsize_tws(2) = 0
        clm_statevecsize = clm_statevecsize + 0
      end do

      clm_varsize_tws(3) = num_layer(1)
      clm_statevecsize = clm_statevecsize + num_layer(1)

      clm_varsize_tws(4) = num_layer(1)
      clm_statevecsize = clm_statevecsize + num_layer(1)

      clm_varsize_tws(5) = 0
      clm_statevecsize = clm_statevecsize + 0

    case(1)

      clm_varsize_tws(1) = num_layer(1)
      clm_statevecsize = clm_statevecsize + num_layer(1)
      clm_varsize_tws(2) = 0
      clm_varsize_tws(3) = 0
      clm_varsize_tws(4) = 0
      clm_varsize_tws(5) = 0

    case(2)

      clm_varsize_tws(1) = num_layer(1)
      clm_statevecsize = clm_statevecsize + num_layer(1)

      clm_varsize_tws(2) = num_layer(4)
      clm_statevecsize = clm_statevecsize + num_layer(4)

      clm_varsize_tws(3) = num_layer(13)
      clm_statevecsize = clm_statevecsize + num_layer(13)

      clm_varsize_tws(4) = num_layer(1)
      clm_statevecsize = clm_statevecsize + num_layer(1)

    case default

      error stop "Unsupported state_setup"

    end select

  end subroutine define_clm_statevec_tws


  !===========================================================================
  ! Annika: new subroutine define_clm_statevec_sif
  !===========================================================================
  !> Define the SIF state vector block (leafc, + leafn for clmupdate_sif=1)
  !>
  !> Appends n_sif_vars values per SIF gridcell to clm_statevec:
  !>   case(1): [leafc_1, ..., leafc_N, leafn_1, ..., leafn_N],  N = num_sif_g
  !>   case(2): [leafc_1, ..., leafc_N]
  !>
  !>   clm_sif_offset + 1             .. clm_sif_offset +   num_sif_g = leafc
  !>   clm_sif_offset + num_sif_g + 1 .. clm_sif_offset + 2*num_sif_g = leafn (case 1)
  !>
  !> SIF gridcells:
  !>   clmupdate_tws=1 : the TWS gridcells (hactiveg_levels(:,1)) in the same order,
  !>                     so a local domain is the same gridcell for TWS and SIF.
  !>                     Call AFTER define_clm_statevec_tws.
  !>   otherwise       : all gridcells with at least one active vegetated patch
  !>                     (SIF-only DA, or SIF together with SWC).
  !>
  !> tlai is not part of the state: CLM5-BGC re-derives it from leafc every step.
  !>
  subroutine define_clm_statevec_sif(mype)

    use PatchType, only : patch

    implicit none
    integer, intent(in) :: mype
    integer :: g, p, k
    logical, allocatable :: has_veg(:)

    select case (clmupdate_sif)
    case(1)          ! DART/CLM5 (Huo, 2026): leafc + leafn
      n_sif_vars = 2
    case(2)          ! leafc only, leafn follows with fixed C:N
      n_sif_vars = 1
    case default
      error stop "Unsupported clmupdate_sif (use 0, 1 or 2)"
    end select

    ! ---- gridcell list of the SIF block
    if (allocated(sif_gridcells)) deallocate(sif_gridcells)
    if (allocated(sif_idx_of_g))  deallocate(sif_idx_of_g)
    allocate(sif_idx_of_g(clm_begg:clm_endg))
    sif_idx_of_g = 0

    if (clmupdate_tws==1) then
      if (num_hactiveg == 0) error stop "define_clm_statevec_sif: call after define_clm_statevec_tws"
      num_sif_g = num_hactiveg
      allocate(sif_gridcells(num_sif_g))
      sif_gridcells(1:num_sif_g) = hactiveg_levels(1:num_sif_g, 1)
    else
      allocate(has_veg(clm_begg:clm_endg))
      has_veg = .false.
      do p = clm_begp, clm_endp
        if (patch%active(p) .and. patch%itype(p) > 0 .and. patch%wtgcell(p) > 0.0_r8) &
          has_veg(patch%gridcell(p)) = .true.          ! itype 0 = bare ground
      end do
      num_sif_g = count(has_veg)
      allocate(sif_gridcells(num_sif_g))
      k = 0
      do g = clm_begg, clm_endg
        if (has_veg(g)) then
          k = k + 1
          sif_gridcells(k) = g
        end if
      end do
      deallocate(has_veg)
    end if

    do k = 1, num_sif_g
      sif_idx_of_g(sif_gridcells(k)) = k
    end do

    ! Record offset BEFORE extending clm_statevecsize
    clm_sif_offset   = clm_statevecsize
    ! obs-equivalent block: n_sif_slots values per gridcell, slot-major:
    !   clm_sif_obs_offset + (slot-1)*num_sif_g + k,  k = sif_idx_of_g(g)
    if (clmsif_mode == 0) then
      n_sif_slots = clmsif_hour_last - clmsif_hour_first + 1
    else
      n_sif_slots = 1
    end if
    clm_sif_obs_offset = clm_sif_offset + n_sif_vars * num_sif_g
    clm_varsize_sif    = (n_sif_vars + n_sif_slots) * num_sif_g
    clm_statevecsize   = clm_statevecsize + clm_varsize_sif

    IF (allocated(sif_obs_eq_g)) DEALLOCATE(sif_obs_eq_g)
    ALLOCATE(sif_obs_eq_g(clm_begg:clm_endg, n_sif_slots))
    sif_obs_eq_g = spval_sif

    ! Allocate gridcell-level increment arrays (begg:endg, zeroed each cycle)
    IF (allocated(leafc_inc_g)) DEALLOCATE(leafc_inc_g)
    IF (allocated(leafn_inc_g)) DEALLOCATE(leafn_inc_g)
    ALLOCATE(leafc_inc_g(clm_begg:clm_endg))
    ALLOCATE(leafn_inc_g(clm_begg:clm_endg))
    leafc_inc_g = 0.0_r8
    leafn_inc_g = 0.0_r8

#ifdef PDAF_DEBUG
    WRITE(*, '(a,i5,a,i8,a,i8,a,i8)') &
      "TSMP-PDAF mype(w)=", mype, &
      " define_clm_statevec_sif: num_sif_g=", num_sif_g, &
      " clm_varsize_sif=", clm_varsize_sif, &
      " clm_sif_offset=", clm_sif_offset
#endif

  end subroutine define_clm_statevec_sif
  !===========================================================================


  subroutine cleanup_clm_statevec()

    implicit none

    IF (allocated(clm_statevec))        deallocate(clm_statevec)
    IF (allocated(state_pdaf2clm_c_p))  deallocate(state_pdaf2clm_c_p)
    IF (allocated(state_pdaf2clm_j_p))  deallocate(state_pdaf2clm_j_p)
    IF (allocated(state_clm2pdaf_p))    deallocate(state_clm2pdaf_p)
    IF (allocated(clm_statevec_orig))   deallocate(clm_statevec_orig)

    !=========================================================================
    !  reset SIF metadata on cleanup
    !=========================================================================
    clm_varsize_sif = 0
    clm_sif_offset  = 0
    n_sif_vars      = 0
    clm_sif_obs_offset = 0
    IF (allocated(sif_obs_eq_g)) DEALLOCATE(sif_obs_eq_g)
    num_sif_g       = 0
    IF (allocated(sif_gridcells)) DEALLOCATE(sif_gridcells)
    IF (allocated(sif_idx_of_g))  DEALLOCATE(sif_idx_of_g)
    IF (allocated(leafc_inc_g)) DEALLOCATE(leafc_inc_g)
    IF (allocated(leafn_inc_g)) DEALLOCATE(leafn_inc_g)
    !=========================================================================

  end subroutine cleanup_clm_statevec


  subroutine set_clm_statevec(tstartcycle, mype)
    use clm_instMod, only : soilstate_inst, waterstate_inst
    use clm_varpar   , only : nlevsoi
    use ColumnType , only : col
    use shr_kind_mod, only: r8 => shr_kind_r8
    implicit none
    integer,intent(in) :: tstartcycle
    integer,intent(in) :: mype
    real(r8), pointer :: swc(:,:)
    real(r8), pointer :: psand(:,:)
    real(r8), pointer :: pclay(:,:)
    real(r8), pointer :: porgm(:,:)
    integer :: i,j,jj,g,c,cc,offset
    integer :: n_c
    character (len = 34) :: fn
    character (len = 34) :: fn2

    cc = 0
    offset = 0

    swc   => waterstate_inst%h2osoi_vol_col
    psand => soilstate_inst%cellsand_col
    pclay => soilstate_inst%cellclay_col
    porgm => soilstate_inst%cellorg_col

#ifdef PDAF_DEBUG
    IF(clmt_printensemble == tstartcycle + 1 .OR. clmt_printensemble == -1) THEN
      IF(clmupdate_swc/=0) THEN
        WRITE(fn2, "(a,i5.5,a,i5.5,a)") "swcstate_", mype, ".integrate.", tstartcycle + 1, ".txt"
        OPEN(unit=71, file=fn2, action="write")
        WRITE (71,"(es22.15)") swc(:,:)
        CLOSE(71)
      END IF
    END IF
#endif

    if(clmupdate_swc==1) then
      call set_clm_statevec_swc
    end if

    if(clmupdate_swc==2) then
      error stop "Not implemented clmupdate_swc.eq.2"
    endif

    if(clmupdate_T==1) then
      error stop "Not implemented: clmupdate_T.eq.1"
    endif

    if(clmupdate_swc==2) then
      error stop "Not implemented: clmupdate_swc.eq.2"
    endif

    if(clmupdate_texture/=0) then
      cc = 1
      do i=1,nlevsoi
        do j=clm_begg,clm_endg
          clm_statevec(cc+1*clm_varsize+offset) = psand(j,i)
          clm_statevec(cc+2*clm_varsize+offset) = pclay(j,i)
          if(clmupdate_texture==2) then
            clm_statevec(cc+3*clm_varsize+offset) = porgm(j,i)
          end if
          cc = cc + 1
        end do
      end do
    endif

    if (clmupdate_tws==1) then
      call set_clm_statevec_tws
    end if

    !=========================================================================
    ! fill SIF state vector block after TWS
    !=========================================================================
    if (clmupdate_sif/=0) then
      call set_clm_statevec_sif
    end if
    !=========================================================================

#ifdef PDAF_DEBUG
    IF(clmt_printensemble == tstartcycle + 1 .OR. clmt_printensemble == -1) THEN
      WRITE(fn, "(a,i5.5,a,i5.5,a)") "clmstate_", mype, ".integrate.", tstartcycle + 1, ".txt"
      OPEN(unit=71, file=fn, action="write")
      DO i = 1, clm_statevecsize
        WRITE (71,"(es22.15)") clm_statevec(i)
      END DO
      CLOSE(71)
    END IF
#endif

  end subroutine set_clm_statevec


  subroutine set_clm_statevec_swc()
    use clm_instMod, only : soilstate_inst, waterstate_inst
    use clm_varpar   , only : nlevsoi
    use ColumnType , only : col
    use shr_kind_mod, only: r8 => shr_kind_r8
    implicit none
    real(r8), pointer :: swc(:,:)
    integer :: j,g,cc,c
    integer :: n_c

    cc = 0

    swc   => waterstate_inst%h2osoi_vol_col

    if (clmstatevec_colmean==1) then

      do cc = 1, clm_statevecsize

        clm_statevec(cc) = 0.0
        n_c = 0

        g = col%gridcell(state_pdaf2clm_c_p(cc))
        j = state_pdaf2clm_j_p(cc)

        do c=clm_begc,clm_endc
          if(col%gridcell(c)==g) then
            if(col%hydrologically_active(c)) then
              clm_statevec(cc) = clm_statevec(cc) + swc(c,j)
              n_c = n_c + 1
            end if
          end if
        end do

        if(n_c == 0) then
          write(*,*) "WARNING: Gridcell g=", g
          write(*,*) "WARNING: Layer    j=", j
          write(*,*) "Grid cell g at layer j without hydrologically active column!"
          clm_statevec(cc) = swc(state_pdaf2clm_c_p(cc), state_pdaf2clm_j_p(cc))
        else
          clm_statevec(cc) = clm_statevec(cc) / real(n_c, r8)
        end if

        clm_statevec_orig(cc) = clm_statevec(cc)

      end do

    else
      do cc = 1, clm_statevecsize
        clm_statevec(cc) = swc(state_pdaf2clm_c_p(cc), state_pdaf2clm_j_p(cc))
      end do
    end if

  end subroutine set_clm_statevec_swc


  !> @author Yorck Ewerdwalbesloh, Anne Springer
  !> @date 29.10.2025
  !> @brief set the state vector for TWS assimilation
  subroutine set_clm_statevec_tws()
    use clm_instMod, only : soilstate_inst, waterstate_inst
    use clm_varpar   , only : nlevsoi
    use ColumnType , only : col
    use shr_kind_mod, only: r8 => shr_kind_r8
    use PatchType, only: patch
    use GridcellType, only: grc
    implicit none

    integer :: j,g,cc,count,c,count_c
    integer :: n_c
    real(r8) :: avg_sum

    real(r8), pointer :: liq(:,:)
    real(r8), pointer :: ice(:,:)
    real(r8), pointer :: snow(:)
    real(r8), pointer :: sfc(:)
    real(r8), pointer :: can(:)
    real(r8), pointer :: TWS(:)

    real(r8), pointer :: tws_state(:)
    real(r8), pointer :: liq_state(:,:)
    real(r8), pointer :: ice_state(:,:)
    real(r8), pointer :: snow_state(:)

    cc = 0

    tws_state  => waterstate_inst%tws_state_before
    liq_state  => waterstate_inst%h2osoi_liq_state_before
    ice_state  => waterstate_inst%h2osoi_ice_state_before
    snow_state => waterstate_inst%h2osno_state_before

    select case (TWS_smoother)
    case(0)
      liq  => waterstate_inst%h2osoi_liq_col
      ice  => waterstate_inst%h2osoi_ice_col
      snow => waterstate_inst%h2osno_col
      sfc  => waterstate_inst%h2osfc_col
      can  => waterstate_inst%h2ocan_patch
      TWS  => waterstate_inst%tws_hactive
    case(1)
      liq  => waterstate_inst%h2osoi_liq_col_mean
      ice  => waterstate_inst%h2osoi_ice_col_mean
      snow => waterstate_inst%h2osno_col_mean
      sfc  => waterstate_inst%h2osfc_col_mean
      can  => waterstate_inst%h2ocan_patch_mean
      TWS  => waterstate_inst%tws_hactive_mean
    case default
      error stop "Unsupported TWS_smoother"
    end select

    select case (state_setup)
      case(0)
        cc = 1
        do j = 1,nlevsoi
          do count = 1, num_layer(j)
            g = hactiveg_levels(count,j)

            clm_statevec(cc) = 0.0
            n_c = 0

            do count_c = 1,num_layer_columns(j)
              c = hactivec_levels(count_c,j)
              if (g==col%gridcell(c)) then
                clm_statevec(cc) = clm_statevec(cc) + liq(c,j) + ice(c,j)
                n_c = n_c + 1
              end if
            end do

            clm_statevec(cc) = clm_statevec(cc) / real(n_c, r8)
            clm_statevec_orig(cc) = clm_statevec(cc)
            liq_state(g,j) = clm_statevec(cc)
            gridcell_state(cc) = g

            if (j==1) then

              clm_statevec(cc+sum(clm_varsize_tws(1:2))) = 0.0
              n_c = 0
              do count_c = 1,num_layer_columns(j)
                c = hactivec_levels(count_c,j)
                if (g==col%gridcell(c)) then
                  clm_statevec(cc+sum(clm_varsize_tws(1:2))) = &
                      clm_statevec(cc+sum(clm_varsize_tws(1:2))) + snow(c)
                  n_c = n_c + 1
                end if
              end do
              clm_statevec(cc+sum(clm_varsize_tws(1:2))) = &
                  clm_statevec(cc+sum(clm_varsize_tws(1:2))) / real(n_c, r8)
              clm_statevec_orig(cc+sum(clm_varsize_tws(1:2))) = &
                  clm_statevec(cc+sum(clm_varsize_tws(1:2)))
              snow_state(g) = clm_statevec(cc+sum(clm_varsize_tws(1:2)))
              gridcell_state(cc+sum(clm_varsize_tws(1:2))) = g

              clm_statevec(cc+sum(clm_varsize_tws(1:3))) = 0.0
              n_c = 0
              do count_c = 1,num_layer_columns(j)
                c = hactivec_levels(count_c,j)
                if (g==col%gridcell(c)) then
                  clm_statevec(cc+sum(clm_varsize_tws(1:3))) = &
                      clm_statevec(cc+sum(clm_varsize_tws(1:3))) + sfc(c)
                  n_c = n_c + 1
                end if
              end do
              clm_statevec(cc+sum(clm_varsize_tws(1:3))) = &
                  clm_statevec(cc+sum(clm_varsize_tws(1:3))) / real(n_c, r8)
              clm_statevec_orig(cc+sum(clm_varsize_tws(1:3))) = &
                  clm_statevec(cc+sum(clm_varsize_tws(1:3)))
              gridcell_state(cc+sum(clm_varsize_tws(1:3))) = g
            end if

            cc = cc+1
          end do
        end do

      case(1)

        cc = 1
        do count = 1, num_layer(1)
          g = hactiveg_levels(count,1)
          clm_statevec(cc) = TWS(g)
          clm_statevec_orig(cc) = TWS(g)
          tws_state(g) = clm_statevec(cc)
          gridcell_state(cc) = g
          cc = cc+1
        end do

      case(2)

        cc = 1
        do count = 1, num_layer(1)
          clm_statevec(cc) = 0
          g = hactiveg_levels(count,1)
          do j = 1, 3
            avg_sum = 0
            n_c = 0
            do count_c = 1,num_layer_columns(j)
              c = hactivec_levels(count_c,j)
              if (g==col%gridcell(c)) then
                avg_sum = avg_sum + liq(c,j) + ice(c,j)
                n_c = n_c+1
              end if
            end do
            if (n_c/=0) clm_statevec(cc) = clm_statevec(cc) + avg_sum / real(n_c, r8)
          end do
          clm_statevec_orig(cc) = clm_statevec(cc)
          liq_state(g,1) = clm_statevec(cc)
          gridcell_state(cc) = g
          cc = cc + 1
        end do

        cc = 1
        do count = 1, num_layer(4)
          clm_statevec(cc+clm_varsize_tws(1)) = 0
          g = hactiveg_levels(count,4)
          do j = 4, 12
            avg_sum = 0
            n_c = 0
            do count_c = 1,num_layer_columns(j)
              c = hactivec_levels(count_c,j)
              if (g==col%gridcell(c)) then
                avg_sum = avg_sum + liq(c,j) + ice(c,j)
                n_c = n_c+1
              end if
            end do
            if (n_c/=0) clm_statevec(cc+clm_varsize_tws(1)) = &
                clm_statevec(cc+clm_varsize_tws(1)) + avg_sum / real(n_c, r8)
          end do
          clm_statevec_orig(cc+clm_varsize_tws(1)) = clm_statevec(cc+clm_varsize_tws(1))
          liq_state(g,2) = clm_statevec(cc+clm_varsize_tws(1))
          gridcell_state(cc+clm_varsize_tws(1)) = g
          cc = cc + 1
        end do

        cc = 1
        do count = 1, num_layer(13)
          clm_statevec(cc+sum(clm_varsize_tws(1:2))) = 0
          g = hactiveg_levels(count,13)
          do j = 13, nlevsoi
            avg_sum = 0
            n_c = 0
            do count_c = 1,num_layer_columns(j)
              c = hactivec_levels(count_c,j)
              if (g==col%gridcell(c)) then
                avg_sum = avg_sum + liq(c,j) + ice(c,j)
                n_c = n_c+1
              end if
            end do
            if (n_c/=0) clm_statevec(cc+sum(clm_varsize_tws(1:2))) = &
                clm_statevec(cc+sum(clm_varsize_tws(1:2))) + avg_sum / real(n_c, r8)
          end do
          clm_statevec_orig(cc+sum(clm_varsize_tws(1:2))) = clm_statevec(cc+sum(clm_varsize_tws(1:2)))
          liq_state(g,3) = clm_statevec(cc+sum(clm_varsize_tws(1:2)))
          gridcell_state(cc+sum(clm_varsize_tws(1:2))) = g
          cc = cc + 1
        end do

        cc = 1
        do count = 1, num_layer(1)
          g = hactiveg_levels(count,1)
          clm_statevec(cc+sum(clm_varsize_tws(1:3))) = 0
          n_c = 0
          do count_c = 1,num_layer_columns(1)
            c = hactivec_levels(count_c,1)
            if (g==col%gridcell(c)) then
              clm_statevec(cc+sum(clm_varsize_tws(1:3))) = &
                  clm_statevec(cc+sum(clm_varsize_tws(1:3))) + snow(c)
              n_c = n_c+1
            end if
          end do
          clm_statevec(cc+sum(clm_varsize_tws(1:3))) = &
              clm_statevec(cc+sum(clm_varsize_tws(1:3))) / real(n_c, r8)
          clm_statevec_orig(cc+sum(clm_varsize_tws(1:3))) = clm_statevec(cc+sum(clm_varsize_tws(1:3)))
          snow_state(g) = clm_statevec(cc+sum(clm_varsize_tws(1:3)))
          gridcell_state(cc+sum(clm_varsize_tws(1:3))) = g
          cc = cc+1
        end do

      case default
        error stop "Unsupported state_setup"

    end select

  end subroutine set_clm_statevec_tws


  !===========================================================================
  ! new subroutine set_clm_statevec_sif
  !===========================================================================
  !>  Fill the SIF state vector block with gridcell-average leafc and leafn
  !>
  !> State vector layout (relative to clm_sif_offset):
  !>   +1 .. +num_sif_g              = leafc [gC/m2] per gridcell
  !>   +num_sif_g+1 .. +2*num_sif_g  = leafn [gN/m2] per gridcell (clmupdate_sif=1)
  !>
  !> Averages are weighted with patch%wtgcell over all active patches of the
  !> gridcell (non-vegetated patches contribute zero). One pass over the patches.
  !>
  subroutine set_clm_statevec_sif()

    use clm_instMod,  only : bgc_vegetation_inst, photosyns_inst
    use PatchType,    only : patch
    use shr_kind_mod, only : r8 => shr_kind_r8
    use clm_varcon,   only : spval

    implicit none

    integer  :: count, g, p, cc_leafc, cc_leafn, cc, islot
    real(r8), allocatable :: lc_g(:), ln_g(:), wt_g(:)
    real(r8), pointer :: leafc(:), leafn(:)

    leafc => bgc_vegetation_inst%cnveg_carbonstate_inst%leafc_patch
    leafn => bgc_vegetation_inst%cnveg_nitrogenstate_inst%leafn_patch

    allocate(lc_g(clm_begg:clm_endg), ln_g(clm_begg:clm_endg), wt_g(clm_begg:clm_endg))
    lc_g = 0.0_r8; ln_g = 0.0_r8; wt_g = 0.0_r8

    do p = clm_begp, clm_endp
      g = patch%gridcell(p)
      if (sif_idx_of_g(g) > 0 .and. patch%active(p) .and. patch%wtgcell(p) > 0.0_r8) then
        if (leafc(p) /= spval .and. leafc(p) >= 0.0_r8) lc_g(g) = lc_g(g) + leafc(p) * patch%wtgcell(p)
        if (leafn(p) /= spval .and. leafn(p) >= 0.0_r8) ln_g(g) = ln_g(g) + leafn(p) * patch%wtgcell(p)
        wt_g(g) = wt_g(g) + patch%wtgcell(p)
      end if
    end do

    do count = 1, num_sif_g
      g        = sif_gridcells(count)
      cc_leafc = clm_sif_offset + count
      cc_leafn = clm_sif_offset + num_sif_g + count
      if (wt_g(g) > 0.0_r8) then
        lc_g(g) = lc_g(g) / wt_g(g)
        ln_g(g) = ln_g(g) / wt_g(g)
      end if
      ! mode 1: window means of leafc/leafn (the increment of the mean is
      ! applied to the current pools in clm_update_sif, as for TWS_smoother=1)
      if (clmsif_mode == 1 .and. sif_acc_on) then
        if (leaf_acc_cnt(g) > 0) then
          lc_g(g) = leafc_acc_sum(g) / real(leaf_acc_cnt(g), r8)
          ln_g(g) = leafn_acc_sum(g) / real(leaf_acc_cnt(g), r8)
        end if
      end if

      clm_statevec(cc_leafc)      = lc_g(g)
      clm_statevec_orig(cc_leafc) = lc_g(g)
      gridcell_state(cc_leafc)    = g     ! used by the localisation

      select case (n_sif_vars)
      case(2)
        clm_statevec(cc_leafn)      = ln_g(g)
        clm_statevec_orig(cc_leafn) = ln_g(g)
        gridcell_state(cc_leafn)    = g
      end select
    end do

    ! ---- SIF observation equivalent from the accumulators (sif_accumulate):
    !      mode 0: hourly means of the current day, mode 1: window mean.
    !      Hours/gridcells without accumulated steps -> 0 here and spval in
    !      sif_obs_eq_g, so their obs are rejected by the QC in obs_SIF_pdafomi.
    call sif_fill_obs_eq()
    do islot = 1, n_sif_slots
      do count = 1, num_sif_g
        g  = sif_gridcells(count)
        cc = clm_sif_obs_offset + (islot-1)*num_sif_g + count
        clm_statevec(cc)      = merge(sif_obs_eq_g(g,islot), 0.0_r8, sif_obs_eq_g(g,islot) < 1.e30_r8)
        clm_statevec_orig(cc) = clm_statevec(cc)
        gridcell_state(cc)    = g
      end do
    end do

    deallocate(lc_g, ln_g, wt_g)

  end subroutine set_clm_statevec_sif


  !===========================================================================
  ! SIF accumulators (Annika): sampling of the model SIF between analyses
  !===========================================================================
  !> Allocate the accumulators. Called once from clm_init after the state
  !> vector is defined. Accumulation is on whenever the SIF module of eCLM is
  !> on (use_sif), independent of the current obs type, so that the buffer is
  !> complete when OMI switches to a SIF observation file.
  subroutine sif_acc_init()
    use clm_varctl, only : use_sif
    implicit none

    clmupdate_sif_par = clmupdate_sif
    sif_acc_on        = use_sif
    if (.not. sif_acc_on) return

    if (clmsif_mode /= 0 .and. clmsif_mode /= 1) &
      error stop "TSMP-PDAF: CLM:sif_mode must be 0 (instantaneous) or 1 (window mean)"
    if (clmsif_mode == 0) then
      if (clmsif_hour_first < 0 .or. clmsif_hour_last > 23 .or. &
          clmsif_hour_last < clmsif_hour_first) &
        error stop "TSMP-PDAF: need 0 <= CLM:sif_hour_first <= CLM:sif_hour_last <= 23"
      n_sif_slots = clmsif_hour_last - clmsif_hour_first + 1
    else
      n_sif_slots = 1
    end if

    if (allocated(sif_acc_sum))   deallocate(sif_acc_sum)
    if (allocated(sif_acc_cnt))   deallocate(sif_acc_cnt)
    if (allocated(leafc_acc_sum)) deallocate(leafc_acc_sum)
    if (allocated(leafn_acc_sum)) deallocate(leafn_acc_sum)
    if (allocated(leaf_acc_cnt))  deallocate(leaf_acc_cnt)
    allocate(sif_acc_sum(clm_begg:clm_endg, n_sif_slots), sif_acc_cnt(clm_begg:clm_endg, n_sif_slots))
    allocate(leafc_acc_sum(clm_begg:clm_endg), leafn_acc_sum(clm_begg:clm_endg), &
             leaf_acc_cnt(clm_begg:clm_endg))
    call sif_acc_reset()
  end subroutine sif_acc_init


  !> Clear the accumulators: after a SIF analysis (clm_update_sif) and, in
  !> mode 0, when a new UTC day starts.
  subroutine sif_acc_reset()
    implicit none
    if (.not. sif_acc_on) return
    sif_acc_sum   = 0.0_r8
    sif_acc_cnt   = 0
    leafc_acc_sum = 0.0_r8
    leafn_acc_sum = 0.0_r8
    leaf_acc_cnt  = 0
  end subroutine sif_acc_reset


  !> Add the current time step. Called from clm_advance after every single
  !> eCLM time step (cime_run(1)).
  !>
  !> Mode 0: the step goes into the slot of the UTC hour in which it starts,
  !>         hour = (tod_end - dtime)/3600; with dtime < 1 h the steps of an
  !>         hour are averaged. Steps outside [hour_first, hour_last] are not used.
  !> Mode 1: every step is used (24 h mean of SIF, leafc, leafn).
  !>
  !> Gridcell means use patch%wtgcell over active patches, as in set_clm_statevec_sif.
  subroutine sif_accumulate()
    use clm_instMod,      only : bgc_vegetation_inst, photosyns_inst
    use PatchType,        only : patch
    use clm_varcon,       only : spval
    use clm_time_manager, only : get_curr_date, get_step_size
    implicit none

    integer  :: yr, mon, day, tod, dtime, ihour, islot, iday, p, g
    real(r8), allocatable :: s_g(:), w_g(:), lc_g(:), ln_g(:), wl_g(:)
    real(r8), pointer :: sifescn(:), leafc(:), leafn(:)

    if (.not. sif_acc_on) return

    dtime = get_step_size()
    ! date/time at the START of the step that has just been completed
    call get_curr_date(yr, mon, day, tod, offset=-dtime)
    iday  = yr*10000 + mon*100 + day

    if (clmsif_mode == 0) then
      ! new UTC day: the hourly buffer of the previous day is no longer needed
      if (iday /= sif_acc_day) then
        call sif_acc_reset()
        sif_acc_day = iday
      end if
      ihour = tod / 3600
      if (ihour < clmsif_hour_first .or. ihour > clmsif_hour_last) return
      islot = ihour - clmsif_hour_first + 1
    else
      islot = 1
    end if

    sifescn => photosyns_inst%sifescn_patch
    leafc   => bgc_vegetation_inst%cnveg_carbonstate_inst%leafc_patch
    leafn   => bgc_vegetation_inst%cnveg_nitrogenstate_inst%leafn_patch

    allocate(s_g(clm_begg:clm_endg), w_g(clm_begg:clm_endg))
    s_g = 0.0_r8; w_g = 0.0_r8
    if (clmsif_mode == 1) then
      allocate(lc_g(clm_begg:clm_endg), ln_g(clm_begg:clm_endg), wl_g(clm_begg:clm_endg))
      lc_g = 0.0_r8; ln_g = 0.0_r8; wl_g = 0.0_r8
    end if

    do p = clm_begp, clm_endp
      g = patch%gridcell(p)
      if (.not. patch%active(p) .or. patch%wtgcell(p) <= 0.0_r8) cycle
      if (sifescn(p) /= spval .and. sifescn(p) == sifescn(p)) then      ! skip spval / NaN
        s_g(g) = s_g(g) + sifescn(p) * patch%wtgcell(p)
        w_g(g) = w_g(g) + patch%wtgcell(p)
      end if
      if (clmsif_mode == 1) then
        if (leafc(p) /= spval .and. leafc(p) >= 0.0_r8) lc_g(g) = lc_g(g) + leafc(p) * patch%wtgcell(p)
        if (leafn(p) /= spval .and. leafn(p) >= 0.0_r8) ln_g(g) = ln_g(g) + leafn(p) * patch%wtgcell(p)
        wl_g(g) = wl_g(g) + patch%wtgcell(p)
      end if
    end do

    do g = clm_begg, clm_endg
      if (w_g(g) > 0.0_r8) then
        sif_acc_sum(g, islot) = sif_acc_sum(g, islot) + s_g(g) / w_g(g)
        sif_acc_cnt(g, islot) = sif_acc_cnt(g, islot) + 1
      end if
      if (clmsif_mode == 1) then
        if (wl_g(g) > 0.0_r8) then        ! same weighting as set_clm_statevec_sif
          leafc_acc_sum(g) = leafc_acc_sum(g) + lc_g(g) / wl_g(g)
          leafn_acc_sum(g) = leafn_acc_sum(g) + ln_g(g) / wl_g(g)
          leaf_acc_cnt(g)  = leaf_acc_cnt(g) + 1
        end if
      end if
    end do

    deallocate(s_g, w_g)
    if (allocated(lc_g)) deallocate(lc_g, ln_g, wl_g)
  end subroutine sif_accumulate


  !> Fill sif_obs_eq_g (begg:endg, n_sif_slots) from the accumulators.
  !> Slots/gridcells without accumulated steps get spval_sif (-> rejected in
  !> the QC of obs_SIF_pdafomi). If accumulation is off (use_sif=.false.,
  !> should not happen with SIF obs), the SIFESCN of the last step is used.
  subroutine sif_fill_obs_eq()
    use clm_instMod, only : photosyns_inst
    use PatchType,   only : patch
    use clm_varcon,  only : spval
    implicit none
    integer  :: g, p, islot
    real(r8), allocatable :: s_g(:), w_g(:)

    sif_obs_eq_g = spval_sif

    if (sif_acc_on) then
      do islot = 1, n_sif_slots
        do g = clm_begg, clm_endg
          if (sif_idx_of_g(g) == 0) cycle
          if (sif_acc_cnt(g, islot) > 0) &
            sif_obs_eq_g(g, islot) = sif_acc_sum(g, islot) / real(sif_acc_cnt(g, islot), r8)
        end do
      end do
    else
      allocate(s_g(clm_begg:clm_endg), w_g(clm_begg:clm_endg))
      s_g = 0.0_r8; w_g = 0.0_r8
      do p = clm_begp, clm_endp
        g = patch%gridcell(p)
        if (sif_idx_of_g(g) == 0) cycle
        if (.not. patch%active(p) .or. patch%wtgcell(p) <= 0.0_r8) cycle
        if (photosyns_inst%sifescn_patch(p) /= spval .and. &
            photosyns_inst%sifescn_patch(p) == photosyns_inst%sifescn_patch(p)) then
          s_g(g) = s_g(g) + photosyns_inst%sifescn_patch(p) * patch%wtgcell(p)
          w_g(g) = w_g(g) + patch%wtgcell(p)
        end if
      end do
      do g = clm_begg, clm_endg
        if (w_g(g) > 0.0_r8) sif_obs_eq_g(g, 1) = s_g(g) / w_g(g)
      end do
      deallocate(s_g, w_g)
    end if
  end subroutine sif_fill_obs_eq
  !===========================================================================


  subroutine update_clm(tstartcycle, mype) bind(C,name="update_clm")
    use clm_time_manager  , only : update_DA_nstep
    use shr_kind_mod , only : r8 => shr_kind_r8
    use clm_instMod, only : waterstate_inst

    implicit none

    integer,intent(in) :: tstartcycle
    integer,intent(in) :: mype

    real(r8), pointer :: h2osoi_liq(:,:)
    real(r8), pointer :: h2osoi_ice(:,:)

    integer :: i
    character (len = 31) :: fn
    character (len = 32) :: fn5
    character (len = 32) :: fn6

    logical :: swc_zero_before_update

    swc_zero_before_update = .false.

#ifdef PDAF_DEBUG
    IF(clmt_printensemble == tstartcycle .OR. clmt_printensemble == -1) THEN
      WRITE(fn, "(a,i5.5,a,i5.5,a)") "clmstate_", mype, ".update.", tstartcycle, ".txt"
      OPEN(unit=71, file=fn, action="write")
      DO i = 1, clm_statevecsize
        WRITE (71,"(es22.15)") clm_statevec(i)
      END DO
      CLOSE(71)
    END IF
#endif

    h2osoi_liq => waterstate_inst%h2osoi_liq_col
    h2osoi_ice => waterstate_inst%h2osoi_ice_col

#ifdef PDAF_DEBUG
    IF(clmt_printensemble == tstartcycle .OR. clmt_printensemble == -1) THEN
      IF(obs_type_update_swc/=0) THEN
        WRITE(fn5, "(a,i5.5,a,i5.5,a)") "h2osoi_liq", mype, ".bef_up.", tstartcycle, ".txt"
        OPEN(unit=71, file=fn5, action="write")
        WRITE (71,"(es22.15)") h2osoi_liq(:,:)
        CLOSE(71)
        WRITE(fn6, "(a,i5.5,a,i5.5,a)") "h2osoi_ice", mype, ".bef_up.", tstartcycle, ".txt"
        OPEN(unit=71, file=fn6, action="write")
        WRITE (71,"(es22.15)") h2osoi_ice(:,:)
        CLOSE(71)
      END IF
    END IF
#endif

    if(obs_type_update_swc==2) then
      error stop "Not implemented: clmupdate_swc.eq.2"
    endif

    call update_DA_nstep()

    if(obs_type_update_swc/=0) then
      call update_clm_swc(tstartcycle, mype)
    endif

    if(obs_type_update_T==1) then
      error stop "Not implemented: clmupdate_T.eq.1"
    endif

    if(obs_type_update_texture/=0) then
      call update_clm_texture(tstartcycle, mype)
    endif

    if (obs_type_update_tws==1) then
      call clm_update_tws
    end if

    !=========================================================================
    ! call clm_update_sif after TWS update
    !=========================================================================
    if (obs_type_update_sif/=0) then
      call clm_update_sif
    end if
    !=========================================================================

  end subroutine update_clm


  subroutine update_clm_swc(tstartcycle, mype)
    use clm_varpar   , only : nlevsoi
    use shr_kind_mod , only : r8 => shr_kind_r8
    use ColumnType , only : col
    use clm_instMod, only : soilstate_inst, waterstate_inst
    use clm_varcon      , only : denh2o, denice, watmin
    use clm_varcon      , only : ispval
    use clm_varcon      , only : spval

    implicit none

    integer,intent(in) :: tstartcycle
    integer,intent(in) :: mype

    real(r8), pointer :: swc(:,:)
    real(r8), pointer :: watsat(:,:)
    real(r8), pointer :: dz(:,:)
    real(r8), pointer :: h2osoi_liq(:,:)
    real(r8), pointer :: h2osoi_ice(:,:)
    real(r8), pointer :: snow_depth(:)
    real(r8), pointer :: liq_inc(:,:), ice_inc(:,:), snow_inc(:)
    real(r8)  :: rliq,rice
    real(r8)  :: watmin_check
    real(r8)  :: watmin_set
    real(r8)  :: swc_update

    integer :: i,j,cc
    character (len = 31) :: fn2
    character (len = 32) :: fn3
    character (len = 32) :: fn4

    logical :: swc_zero_before_update

    cc = 0
    swc_zero_before_update = .false.

    swc        => waterstate_inst%h2osoi_vol_col
    watsat     => soilstate_inst%watsat_col
    dz         => col%dz
    h2osoi_liq => waterstate_inst%h2osoi_liq_col
    h2osoi_ice => waterstate_inst%h2osoi_ice_col
    snow_depth => waterstate_inst%snow_depth_col
    liq_inc    => waterstate_inst%h2osoi_liq_col_inc
    ice_inc    => waterstate_inst%h2osoi_ice_col_inc
    snow_inc   => waterstate_inst%h2osno_col_inc

    if(clmwatmin_switch==3) then
      watmin_check = 0.00
      watmin_set = 0.05
    else if(clmwatmin_switch==5) then
      watmin_check = watmin
      watmin_set = watmin
    else
      watmin_check = 0.0
      watmin_set = 0.0
    end if

    do i = 1,nlevsoi
      do j = clm_begc,clm_endc
        liq_inc(j,i) = h2osoi_liq(j,i)
        ice_inc(j,i) = h2osoi_ice(j,i)
        if (i==1) snow_inc(j) = waterstate_inst%h2osno_col(j)
      end do
    end do

    do i=1,nlevsoi
      do j=clm_begc,clm_endc

        if( (clmswc_mask_snow == 0) .or. snow_depth(j) < 0.001 ) then
        if(state_clm2pdaf_p(j,i) /= ispval) then

          if(swc(j,i)==0.0) then
            swc_zero_before_update = .true.
            rliq = spval
            rice = spval
          else
            swc_zero_before_update = .false.
            rliq = h2osoi_liq(j,i)/(dz(j,i)*denh2o*swc(j,i))
            rice = h2osoi_ice(j,i)/(dz(j,i)*denice*swc(j,i))
          end if

          if (clmstatevec_colmean==1) then
            if( abs(clm_statevec(state_clm2pdaf_p(j,i)) - &
                    clm_statevec_orig(state_clm2pdaf_p(j,i))) <= 1.0e-7) cycle
            swc_update = swc(j,i) * clm_statevec(state_clm2pdaf_p(j,i)) / &
                                    clm_statevec_orig(state_clm2pdaf_p(j,i))
          else
            swc_update = clm_statevec(state_clm2pdaf_p(j,i))
          end if

          if(swc_update<=watmin_check) then
            swc(j,i) = watmin_set
          else if(swc_update>=watsat(j,i)) then
            swc(j,i) = watsat(j,i)
          else
            swc(j,i) = swc_update
          endif

          if (ieee_is_nan(swc(j,i))) then
            swc(j,i) = watmin_set
            print *, "WARNING: swc at j,i is nan: ", j, i
          endif

          if(swc_zero_before_update) then
#ifdef PDAF_DEBUG
            print *, "WARNING: Update of zero-swc"
            print *, "WARNING: Any new H2O added to h2osoi_liq(j,i) with j,i = ", j, i
#endif
            h2osoi_liq(j,i) = swc(j,i) * dz(j,i)*denh2o
            h2osoi_ice(j,i) = 0.0
          else
            h2osoi_liq(j,i) = swc(j,i) * dz(j,i)*denh2o*rliq
            h2osoi_ice(j,i) = swc(j,i) * dz(j,i)*denice*rice
          end if

        end if
        end if

      end do
    end do

#ifdef PDAF_DEBUG
    IF(clmt_printensemble == tstartcycle .OR. clmt_printensemble == -1) THEN
      WRITE(fn3, "(a,i5.5,a,i5.5,a)") "h2osoi_liq", mype, ".update.", tstartcycle, ".txt"
      OPEN(unit=71, file=fn3, action="write")
      WRITE (71,"(es22.15)") h2osoi_liq(:,:)
      CLOSE(71)
      WRITE(fn4, "(a,i5.5,a,i5.5,a)") "h2osoi_ice", mype, ".update.", tstartcycle, ".txt"
      OPEN(unit=71, file=fn4, action="write")
      WRITE (71,"(es22.15)") h2osoi_ice(:,:)
      CLOSE(71)
      WRITE(fn2, "(a,i5.5,a,i5.5,a)") "swcstate_", mype, ".update.", tstartcycle, ".txt"
      OPEN(unit=71, file=fn2, action="write")
      WRITE (71,"(es22.15)") swc(:,:)
      CLOSE(71)
    END IF
#endif

    do i = 1,nlevsoi
      do j=clm_begc,clm_endc
        liq_inc(j,i) = h2osoi_liq(j,i)-liq_inc(j,i)
        ice_inc(j,i) = h2osoi_ice(j,i)-ice_inc(j,i)
        if (i==1) snow_inc(j) = waterstate_inst%h2osno_col(j)-snow_inc(j)
      end do
    end do

  end subroutine update_clm_swc


  subroutine update_clm_texture(tstartcycle, mype)
    use clm_varpar   , only : nlevsoi
    use shr_kind_mod , only : r8 => shr_kind_r8
    use clm_instMod, only : soilstate_inst

    implicit none

    integer,intent(in) :: tstartcycle
    integer,intent(in) :: mype

    integer :: i,j,cc,offset

    real(r8), pointer :: psand(:,:)
    real(r8), pointer :: pclay(:,:)
    real(r8), pointer :: porgm(:,:)

    cc = 0
    offset = 0

    psand => soilstate_inst%cellsand_col
    pclay => soilstate_inst%cellclay_col
    porgm => soilstate_inst%cellorg_col

    cc = 1
    do i=1,nlevsoi
      do j=clm_begg,clm_endg
        psand(j,i) = clm_statevec(cc+1*clm_varsize+offset)
        pclay(j,i) = clm_statevec(cc+2*clm_varsize+offset)
        if(clmupdate_texture==2) then
          porgm(j,i) = clm_statevec(cc+3*clm_varsize+offset)
        end if
        cc = cc + 1
      end do
    end do
    call clm_correct_texture
    call clm_texture_to_parameters

  end subroutine update_clm_texture


  !> @author Yorck Ewerdwalbesloh, Anne Springer
  !> @date 29.10.2025
  !> @brief update water storages from TWS assimilation
  subroutine clm_update_tws()

    use clm_varpar   , only : nlevsoi, nlevsno
    use shr_kind_mod, only: r8 => shr_kind_r8
    use clm_varcon, only: watmin, denh2o, denice, averaging_var
    use ColumnType, only : col
    use clm_instMod, only : soilstate_inst, waterstate_inst

    implicit none

    integer :: c, j

    real(r8), pointer :: liq(:,:), ice(:,:), swc(:,:)
    real(r8), pointer :: dz(:,:), zi(:,:), z(:,:)
    real(r8), pointer :: watsat(:,:), snow(:), snow_depth(:)
    integer, pointer  :: snl(:)

    real(r8), pointer :: liq_mean(:,:), ice_mean(:,:), snow_mean(:)
    real(r8), pointer :: liq_inc(:,:), ice_inc(:,:), snow_inc(:)
    real(r8), pointer :: TWS(:)

    call assign_pointers()
    averaging_var = 0
    call initialize_increments()

    select case (state_setup)
    case(0)
      call update_state_0()
    case(1)
      call update_state_1()
    case(2)
      call update_state_2()
    case default
      error stop "Unsupported state_setup"
    end select

    call finalize_increments()

    contains

    subroutine assign_pointers()
      liq        => waterstate_inst%h2osoi_liq_col
      ice        => waterstate_inst%h2osoi_ice_col
      swc        => waterstate_inst%h2osoi_vol_col
      dz         => col%dz
      zi         => col%zi
      z          => col%z
      watsat     => soilstate_inst%watsat_col
      snow       => waterstate_inst%h2osno_col
      snow_depth => waterstate_inst%snow_depth_col
      snl        => col%snl
      select case (TWS_smoother)
      case(0)
        liq_mean  => waterstate_inst%h2osoi_liq_col
        ice_mean  => waterstate_inst%h2osoi_ice_col
        snow_mean => waterstate_inst%h2osno_col
      case default
        liq_mean  => waterstate_inst%h2osoi_liq_col_mean
        ice_mean  => waterstate_inst%h2osoi_ice_col_mean
        snow_mean => waterstate_inst%h2osno_col_mean
      end select
      liq_inc  => waterstate_inst%h2osoi_liq_col_inc
      ice_inc  => waterstate_inst%h2osoi_ice_col_inc
      snow_inc => waterstate_inst%h2osno_col_inc
      TWS      => waterstate_inst%tws_hactive
    end subroutine assign_pointers

    subroutine initialize_increments()
      integer :: j, count, c
      liq_inc(:,:) = 0.0
      ice_inc(:,:) = 0.0
      snow_inc(:)  = 0.0
      do j = 1,nlevsoi
        do count = 1,num_layer_columns(j)
          c = hactivec_levels(count,j)
          liq_inc(c,j) = liq(c,j)
          ice_inc(c,j) = ice(c,j)
          if (j==1) snow_inc(c) = snow(c)
        end do
      end do
    end subroutine initialize_increments

    subroutine finalize_increments()
      integer :: j, count, c
      do j = 1,nlevsoi
        do count = 1,num_layer_columns(j)
          c = hactivec_levels(count,j)
          liq_inc(c,j) = liq(c,j)-liq_inc(c,j)
          ice_inc(c,j) = ice(c,j)-ice_inc(c,j)
          if (j==1) snow_inc(c) = snow(c)-snow_inc(c)
        end do
      end do
    end subroutine finalize_increments

    subroutine update_state_0()
      real(r8) :: inc
      integer :: c, j, count, g, cc, count_c
      cc = 1
      do j = 1,nlevsoi
        do count = 1, num_layer(j)
          g = hactiveg_levels(count,j)
          inc = clm_statevec(cc)-clm_statevec_orig(cc)
          if (abs(inc)>1.e-10_r8) then
            do count_c = 1, num_layer_columns(j)
              c = hactivec_levels(count_c,j)
              if (col%gridcell(c)==g) then
                call update_soil_layer(c, j, inc, liq_mean(c,j), ice_mean(c,j), clm_statevec_orig(cc))
              end if
            end do
          end if
          cc = cc+1
        end do
      end do
      cc = 1
      do count = 1, num_layer(1)
        g = hactiveg_levels(count,1)
        inc = clm_statevec(cc+sum(clm_varsize_tws(1:2))) - clm_statevec_orig(cc+sum(clm_varsize_tws(1:2)))
        if (abs(inc)>1.e-10_r8) then
          do count_c = 1, num_layer_columns(1)
            c = hactivec_levels(count_c,1)
            if (col%gridcell(c)==g) then
              if (snl(c) < 0) call scale_snow(c, inc*snow_mean(c)/clm_statevec_orig(cc+sum(clm_varsize_tws(1:2))))
              if (snow(c) < 0._r8) call zero_snow_layers(c)
            end if
          end do
        end if
        cc = cc+1
      end do
    end subroutine update_state_0

    subroutine update_state_1()
      real(r8) :: inc
      integer :: c, j, count, g, cc, count_c
      cc = 1
      do count = 1, num_layer(1)
        g = hactiveg_levels(count,1)
        inc = clm_statevec(cc)-clm_statevec_orig(cc)
        if (abs(inc)>1.e-10_r8) then
          do j = 1,nlevsoi
            do count_c = 1,num_layer_columns(j)
              c = hactivec_levels(count_c,j)
              if (col%gridcell(c)==g) then
                call update_soil_layer(c, j, inc, liq_mean(c,j), ice_mean(c,j), clm_statevec_orig(cc))
              end if
            end do
          end do
          do count_c = 1,num_layer_columns(1)
            c = hactivec_levels(count_c,1)
            if (col%gridcell(c)==g) then
              if (snl(c) < 0) call scale_snow(c, inc*snow_mean(c)/clm_statevec_orig(cc))
              if (snow(c) < 0._r8) call zero_snow_layers(c)
            end if
          end do
        end if
        cc = cc+1
      end do
    end subroutine update_state_1

    subroutine update_state_2()
      real(r8) :: inc
      integer :: c, j, count, g, cc, count_c
      cc = 1
      do count = 1, num_layer(1)
        g = hactiveg_levels(count,1)
        inc = clm_statevec(cc)-clm_statevec_orig(cc)
        if (abs(inc)>1.e-10_r8) then
          do j = 1,3
            do count_c = 1,num_layer_columns(j)
              c = hactivec_levels(count_c,j)
              if (col%gridcell(c)==g) call update_soil_layer(c, j, inc, liq_mean(c,j), ice_mean(c,j), clm_statevec_orig(cc))
            end do
          end do
        end if
        cc = cc+1
      end do
      cc = 1
      do count = 1, num_layer(4)
        g = hactiveg_levels(count,4)
        inc = clm_statevec(cc+clm_varsize_tws(1))-clm_statevec_orig(cc+clm_varsize_tws(1))
        if (abs(inc)>1.e-10_r8) then
          do j = 4,12
            do count_c = 1,num_layer_columns(j)
              c = hactivec_levels(count_c,j)
              if (col%gridcell(c)==g) call update_soil_layer(c, j, inc, liq_mean(c,j), ice_mean(c,j), clm_statevec_orig(cc+clm_varsize_tws(1)))
            end do
          end do
        end if
        cc = cc+1
      end do
      cc = 1
      do count = 1, num_layer(13)
        g = hactiveg_levels(count,13)
        inc = clm_statevec(cc+sum(clm_varsize_tws(1:2)))-clm_statevec_orig(cc+sum(clm_varsize_tws(1:2)))
        if (abs(inc)>1.e-10_r8) then
          do j = 13,nlevsoi
            do count_c = 1,num_layer_columns(j)
              c = hactivec_levels(count_c,j)
              if (col%gridcell(c)==g) call update_soil_layer(c, j, inc, liq_mean(c,j), ice_mean(c,j), clm_statevec_orig(cc+sum(clm_varsize_tws(1:2))))
            end do
          end do
        end if
        cc = cc+1
      end do
      cc = 1
      do count = 1, num_layer(1)
        g = hactiveg_levels(count,1)
        inc = clm_statevec(cc+sum(clm_varsize_tws(1:3))) - clm_statevec_orig(cc+sum(clm_varsize_tws(1:3)))
        if (abs(inc)>1.e-10_r8) then
          do count_c = 1, num_layer_columns(1)
            c = hactivec_levels(count_c,1)
            if (col%gridcell(c)==g) then
              if (snl(c) < 0) call scale_snow(c, inc*snow_mean(c)/clm_statevec_orig(cc+sum(clm_varsize_tws(1:3))))
              if (snow(c) < 0._r8) call zero_snow_layers(c)
            end if
          end do
        end if
        cc = cc+1
      end do
    end subroutine update_state_2

    subroutine update_soil_layer(c, j, inc, liq_mean_cj, ice_mean_cj, vec_orig)
      real(r8), intent(in) :: inc, liq_mean_cj, ice_mean_cj, vec_orig
      integer, intent(in) :: c, j
      real(r8) :: inc_col, var_temp

      inc_col = inc * liq_mean_cj / vec_orig
      if (inc_col /= inc_col) inc_col = 0.0_r8
      if (abs(inc_col) > max_inc * liq(c,j)) inc_col = sign(max_inc * liq(c,j), inc_col)
      liq(c,j) = max(watmin, liq(c,j) + inc_col)

      inc_col = inc * ice_mean_cj / vec_orig
      if (inc_col /= inc_col) inc_col = 0.0_r8
      if (abs(inc_col) > max_inc * ice(c,j)) inc_col = sign(max_inc * ice(c,j), inc_col)
      ice(c,j) = max(0._r8, ice(c,j) + inc_col)

      swc(c,j) = liq(c,j)/(dz(c,j)*denh2o) + ice(c,j)/(dz(c,j)*denice)

      if (j > 1 .and. swc(c,j) - watsat(c,j) > 0.00001_r8) then
        var_temp = watsat(c,j) / swc(c,j)
        liq(c,j) = max(watmin, liq(c,j) * var_temp)
        ice(c,j) = max(0._r8, watsat(c,j)*dz(c,j)*denice - liq(c,j)*denice/denh2o)
        swc(c,j) = watsat(c,j)
        if (abs(ice(c,j)) < 1.e-10_r8) ice(c,j) = 0._r8
      end if
    end subroutine update_soil_layer

    subroutine scale_snow(c, inc)
      integer, intent(in) :: c
      real(r8), intent(in) :: inc
      real(r8) :: scale, inc_col
      integer :: j

      inc_col = inc
      if (inc_col /= inc_col) inc_col = 0.0
      if (abs(inc_col)>max_inc*snow(c)) inc_col = sign(max_inc*snow(c),inc_col)
      inc_col = snow(c) + inc_col
      scale = inc_col / snow(c)
      snow(c) = inc_col
      do j = 0, snl(c)+1, -1
        liq(c,j) = liq(c,j)*scale
        ice(c,j) = ice(c,j)*scale
        dz(c,j)  = dz(c,j)*scale
        zi(c,j)  = zi(c,j)*scale
        z(c,j)   = z(c,j)*scale
      end do
      zi(c,snl(c)) = zi(c,snl(c))*scale
      snow_depth(c) = snow_depth(c)*scale
    end subroutine scale_snow

    subroutine zero_snow_layers(c)
      integer, intent(in) :: c
      integer :: j

      if (snl(c) < 0) then
        do j = 0, snl(c)+1, -1
          liq(c,j)  = 0.0_r8
          ice(c,j)  = 1.e-8_r8
          dz(c,j)   = 1.e-8_r8
          zi(c,j-1) = sum(dz(c,j:0)) * -1._r8
          if (j == 0) then
            z(c,j) = zi(c,j-1) / 2._r8
          else
            z(c,j) = sum(zi(c,j-1:j)) / 2._r8
          end if
        end do
      else
        liq(c,0) = 0.0_r8
        ice(c,0) = 1.e-8_r8
        dz(c,0)  = 1.e-8_r8
        zi(c,-1) = dz(c,0) * -1._r8
        z(c,0)   = zi(c,-1) / 2._r8
      end if

      snow_depth(c) = sum(dz(c,-nlevsno+1:0))
      snow(c)       = sum(ice(c,-nlevsno+1:0))
    end subroutine zero_snow_layers

  end subroutine clm_update_tws


  !===========================================================================
  ! new subroutine clm_update_sif
  !===========================================================================
  !> Apply the SIF analysis to the CLM leaf carbon and nitrogen pools
  !>
  !> The gridcell-average analysis is mapped back onto the patches with a
  !> multiplicative factor (posterior/prior of the gridcell average):
  !>   - keeps the distribution between PFTs,
  !>   - cannot create negative pools,
  !>   - patches without leaves (leafc = 0, e.g. before green-up or bare soil)
  !>     stay at zero, i.e. DA does not let vegetation sprout (as in DART/CLM5).
  !> The factor is limited to 1 +- max_inc_sif, and the pools are clamped to
  !> [0, leafc_max_sif] and [0, leafn_max_sif].
  !>
  !> case(1): leafc and leafn are both in the state and scaled with their own factors.
  !> case(2): only leafc is in the state; leafn is scaled with the realised leafc
  !>          change, so the leaf C:N ratio of every patch stays unchanged.
  !>
  !> tlai/elai are not touched; CLM5-BGC re-derives them from leafc.
  !> NOTE: switch off the CN balance check for the first step after the update
  !> (CNBalanceCheckMod), otherwise the changed pools trigger a balance error.
  !>
  subroutine clm_update_sif()
    use clm_instMod,  only : bgc_vegetation_inst
    use PatchType,    only : patch
    use shr_kind_mod, only : r8 => shr_kind_r8
    implicit none
    integer  :: count, g, p, cc_leafc, cc_leafn
    real(r8) :: lc_before, ln_before
    real(r8), allocatable :: sc_c(:), sc_n(:), wt_g(:)
    real(r8), pointer :: leafc(:), leafn(:)

    leafc => bgc_vegetation_inst%cnveg_carbonstate_inst%leafc_patch
    leafn => bgc_vegetation_inst%cnveg_nitrogenstate_inst%leafn_patch

    allocate(sc_c(clm_begg:clm_endg), sc_n(clm_begg:clm_endg), wt_g(clm_begg:clm_endg))
    sc_c = 1.0_r8; sc_n = 1.0_r8; wt_g = 0.0_r8
    leafc_inc_g = 0.0_r8
    leafn_inc_g = 0.0_r8

    ! ---- scaling factor per gridcell (posterior / prior of the gridcell average)
    !      sif_mode=1: prior/posterior are WINDOW MEANS of leafc/leafn; the relative
    !      increment of the mean is applied to the current pools (cf. TWS_smoother=1)
    do count = 1, num_sif_g
      g        = sif_gridcells(count)
      cc_leafc = clm_sif_offset + count
      cc_leafn = clm_sif_offset + num_sif_g + count
      sc_c(g)  = sif_scale(clm_statevec_orig(cc_leafc), clm_statevec(cc_leafc))
      select case (obs_type_update_sif)
      case(1)                       ! leafn is part of the state
        sc_n(g) = sif_scale(clm_statevec_orig(cc_leafn), clm_statevec(cc_leafn))
      case default                  ! leafn follows the realised leafc change (below)
        sc_n(g) = sc_c(g)
      end select
    end do

    ! ---- apply to the patches (one pass); store the realised gridcell increments
    do p = clm_begp, clm_endp
      g = patch%gridcell(p)
      if (sif_idx_of_g(g) == 0) cycle
      if (.not. patch%active(p) .or. patch%wtgcell(p) <= 0.0_r8) cycle

      lc_before = leafc(p)
      ln_before = leafn(p)
      if (sc_c(g) /= 1.0_r8) leafc(p) = max(0.0_r8, min(leafc_max_sif, lc_before * sc_c(g)))

      select case (obs_type_update_sif)
      case(1)
        if (sc_n(g) /= 1.0_r8) leafn(p) = max(0.0_r8, min(leafn_max_sif, ln_before * sc_n(g)))
      case default
        ! keep the C:N of the patch: leafn follows the realised leafc change (incl. clamping)
        if (lc_before > 0.0_r8) leafn(p) = max(0.0_r8, min(leafn_max_sif, ln_before * leafc(p) / lc_before))
      end select

      leafc_inc_g(g) = leafc_inc_g(g) + (leafc(p) - lc_before) * patch%wtgcell(p)
      leafn_inc_g(g) = leafn_inc_g(g) + (leafn(p) - ln_before) * patch%wtgcell(p)
      wt_g(g)        = wt_g(g) + patch%wtgcell(p)
    end do

    where (wt_g > 0.0_r8)
      leafc_inc_g = leafc_inc_g / wt_g
      leafn_inc_g = leafn_inc_g / wt_g
    end where

    deallocate(sc_c, sc_n, wt_g)

    ! start a new accumulation window / daily buffer after the SIF analysis
    call sif_acc_reset()

  contains

    real(r8) function sif_scale(old_val, new_val)
      real(r8), intent(in) :: old_val, new_val
      if (abs(new_val - old_val) > 1.0e-10_r8 .and. old_val > 1.0e-8_r8) then
        sif_scale = max(new_val, 0.0_r8) / old_val
        if (abs(sif_scale - 1.0_r8) > max_inc_sif) &
          sif_scale = 1.0_r8 + sign(max_inc_sif, sif_scale - 1.0_r8)
      else
        sif_scale = 1.0_r8
      end if
    end function sif_scale

  end subroutine clm_update_sif
  !===========================================================================


  subroutine clm_correct_texture()

    use clm_varpar   , only : nlevsoi
    use shr_kind_mod , only : r8 => shr_kind_r8
    use clm_instMod, only : soilstate_inst
    use CNSharedParamsMod, only : CNParamsShareInst

    implicit none

    integer :: c,lev
    real(r8) :: clay,sand,ttot,orgm
    real(r8), pointer :: psand(:,:)
    real(r8), pointer :: pclay(:,:)
    real(r8), pointer :: porgm(:,:)

    psand => soilstate_inst%cellsand_col
    pclay => soilstate_inst%cellclay_col
    porgm => soilstate_inst%cellorg_col

    do c = clm_begg,clm_endg
      do lev = 1,nlevsoi
         clay = pclay(c,lev)
         sand = psand(c,lev)
         if(sand<=0.0) sand = 1.0
         if(clay<=0.0) clay = 1.0
         ttot = sand + clay
         if(ttot>100) then
             sand = sand/ttot * 100.0
             clay = clay/ttot * 100.0
         end if
         pclay(c,lev) = clay
         psand(c,lev) = sand
         if(clmupdate_texture==2) then
           orgm = (porgm(c,lev) / CNParamsShareInst%organic_max) * 100.0
           if(orgm<=0.0) orgm = 0.0
           if(orgm>=100.0) orgm = 100.0
           porgm(c,lev) = (orgm / 100.0)* CNParamsShareInst%organic_max
         end if
       end do
    end do
  end subroutine clm_correct_texture

  subroutine clm_texture_to_parameters()
    use clm_varpar   , only : nlevsoi
    use clm_varcon   , only : zsoi, secspday
    use shr_kind_mod , only : r8 => shr_kind_r8
    use clm_instMod, only : soilstate_inst
    use FuncPedotransferMod , only : pedotransf, get_ipedof
    use CNSharedParamsMod, only : CNParamsShareInst
    implicit none

    real(r8), parameter :: om_tkm        = 0.25_r8
    real(r8), parameter :: om_watsat_lake = 0.9_r8
    real(r8), parameter :: om_hksat_lake  = 0.1_r8
    real(r8), parameter :: om_sucsat_lake = 10.3_r8
    real(r8), parameter :: om_b_lake      = 2.7_r8
    real(r8) :: om_watsat, om_hksat, om_sucsat
    real(r8), parameter :: om_csol  = 2.5_r8
    real(r8), parameter :: om_tkd   = 0.05_r8
    real(r8) :: om_b
    real(r8), parameter :: zsapric  = 0.5_r8
    real(r8), parameter :: pcalpha  = 0.5_r8
    real(r8), parameter :: pcbeta   = 0.139_r8
    real(r8) :: perc_frac, perc_norm, uncon_hksat, uncon_frac
    real(r8) :: bd, tkm, xksat

    integer  :: ipedof,c,lev
    real(r8) :: clay,sand,om_frac
    real(r8), pointer :: psand(:,:)
    real(r8), pointer :: pclay(:,:)
    real(r8), pointer :: porgm(:,:)

    psand => soilstate_inst%cellsand_col
    pclay => soilstate_inst%cellclay_col
    porgm => soilstate_inst%cellorg_col

    do c = clm_begg,clm_endg
      do lev = 1,nlevsoi
         clay    = pclay(c,lev)
         sand    = psand(c,lev)
         om_frac = porgm(c,lev) / CNParamsShareInst%organic_max

         ipedof=get_ipedof(0)
         call pedotransf(ipedof, sand, clay, &
                         soilstate_inst%watsat_col(c,lev), &
                         soilstate_inst%bsw_col(c,lev), &
                         soilstate_inst%sucsat_col(c,lev), &
                         xksat)

         om_watsat = max(0.93_r8 - 0.1_r8   *(zsoi(lev)/zsapric), 0.83_r8)
         om_b      = min(2.7_r8  + 9.3_r8   *(zsoi(lev)/zsapric), 12.0_r8)
         om_sucsat = min(10.3_r8 - 0.2_r8   *(zsoi(lev)/zsapric), 10.1_r8)
         om_hksat  = max(0.28_r8 - 0.2799_r8*(zsoi(lev)/zsapric), xksat)

         soilstate_inst%bd_col(c,lev) = (1._r8-soilstate_inst%watsat_col(c,lev))*2.7e3_r8
         soilstate_inst%watsat_col(c,lev) = (1._r8-om_frac)*soilstate_inst%watsat_col(c,lev)+om_watsat*om_frac
         tkm = (1._r8-om_frac)*(8.80_r8*sand+2.92_r8*clay)/(sand+clay)+om_tkm*om_frac
         soilstate_inst%bsw_col(c,lev) = (1._r8-om_frac)*(2.91_r8+0.159_r8*clay)+om_frac*om_b
         soilstate_inst%sucsat_col(c,lev) = (1._r8-om_frac)*soilstate_inst%sucsat_col(c,lev)+om_sucsat*om_frac
         soilstate_inst%hksat_min_col(c,lev) = xksat

         if (om_frac > pcalpha) then
            perc_norm = (1._r8 - pcalpha)**(-pcbeta)
            perc_frac = perc_norm*(om_frac - pcalpha)**pcbeta
         else
            perc_frac = 0._r8
         endif

         uncon_frac = (1._r8-om_frac)+(1._r8-perc_frac)*om_frac

         if (om_frac < 1._r8) then
            uncon_hksat = uncon_frac/((1._r8-om_frac)/xksat+((1._r8-perc_frac)*om_frac)/om_hksat)
         else
            uncon_hksat = 0._r8
         end if

         soilstate_inst%hksat_col(c,lev)  = uncon_frac*uncon_hksat + (perc_frac*om_frac)*om_hksat
         soilstate_inst%tkmg_col(c,lev)   = tkm**(1._r8-soilstate_inst%watsat_col(c,lev))
         soilstate_inst%tksatu_col(c,lev) = soilstate_inst%tkmg_col(c,lev)*0.57_r8**soilstate_inst%watsat_col(c,lev)
         soilstate_inst%tkdry_col(c,lev)  = ((0.135_r8*soilstate_inst%bd_col(c,lev)+64.7_r8)/ &
             (2.7e3_r8-0.947_r8*soilstate_inst%bd_col(c,lev)))*(1._r8-om_frac)+om_tkd*om_frac
         soilstate_inst%csol_col(c,lev)   = ((1._r8-om_frac)*(2.128_r8*sand+2.385_r8*clay)/(sand+clay)+om_csol*om_frac)*1.e6_r8
         soilstate_inst%watdry_col(c,lev) = soilstate_inst%watsat_col(c,lev)* &
             (316230._r8/soilstate_inst%sucsat_col(c,lev))**(-1._r8/soilstate_inst%bsw_col(c,lev))
         soilstate_inst%watopt_col(c,lev) = soilstate_inst%watsat_col(c,lev)* &
             (158490._r8/soilstate_inst%sucsat_col(c,lev))**(-1._r8/soilstate_inst%bsw_col(c,lev))
         soilstate_inst%watfc_col(c,lev)  = soilstate_inst%watsat_col(c,lev)* &
             (0.1_r8/(soilstate_inst%hksat_col(c,lev)*secspday))**(1._r8/(2._r8*soilstate_inst%bsw_col(c,lev)+3._r8))
      end do
    end do
  end subroutine clm_texture_to_parameters

#endif

  subroutine domain_def_clm(lon_clmobs, lat_clmobs, dim_obs, &
                            longxy, latixy, longxy_obs, latixy_obs)
    use spmdMod,   only : npes, iam
    use domainMod, only : ldomain
    use decompMod, only : get_proc_total, get_proc_bounds, ldecomp

    implicit none
    real, intent(in) :: lon_clmobs(:)
    real, intent(in) :: lat_clmobs(:)
    integer, intent(in) :: dim_obs
    integer, allocatable, intent(inout) :: longxy(:)
    integer, allocatable, intent(inout) :: latixy(:)
    integer, allocatable, intent(inout) :: longxy_obs(:)
    integer, allocatable, intent(inout) :: latixy_obs(:)
    integer :: ni, nj, ii, jj, kk, cid, ier, ncells, nlunits
    integer :: ncols, counter
    integer :: npatches, ncohorts
    real :: minlon, minlat, maxlon, maxlat
    real(r8), pointer :: lon(:)
    real(r8), pointer :: lat(:)
    integer :: begg, endg

    lon => ldomain%lonc
    lat => ldomain%latc
    ni = ldomain%ni
    nj = ldomain%nj

    call get_proc_total(iam, ncells, nlunits, ncols, npatches, ncohorts)
    call get_proc_bounds(begg=begg, endg=endg)

    if(allocated(longxy)) deallocate(longxy)
    allocate(longxy(ncells), stat=ier)
    if(allocated(latixy)) deallocate(latixy)
    allocate(latixy(ncells), stat=ier)

    longxy(:) = 0
    latixy(:) = 0

    counter = 1
    do ii = 1, nj
      do jj = 1, ni
        cid = (ii-1)*ni + jj
        do kk = begg, endg
          if(cid == ldecomp%gdc2glo(kk)) then
            latixy(counter) = ii
            longxy(counter) = jj
            counter = counter + 1
          end if
        end do
      end do
    end do

    minlon = MINVAL(lon(:) + 180)
    maxlon = MAXVAL(lon(:) + 180)
    minlat = MINVAL(lat(:) + 90)
    maxlat = MAXVAL(lat(:) + 90)

    if(allocated(longxy_obs)) deallocate(longxy_obs)
    allocate(longxy_obs(dim_obs), stat=ier)
    if(allocated(latixy_obs)) deallocate(latixy_obs)
    allocate(latixy_obs(dim_obs), stat=ier)

    do i = 1, dim_obs
       if(((lon_clmobs(i) + 180) - minlon) /= 0 .and. &
         ((lat_clmobs(i) + 90) - minlat) /= 0) then
          longxy_obs(i) = ceiling(((lon_clmobs(i)+180)-minlon)*ni/(maxlon-minlon))
          latixy_obs(i) = ceiling(((lat_clmobs(i)+ 90)-minlat)*nj/(maxlat-minlat))
        else if(((lon_clmobs(i)+180)-minlon)==0 .and. ((lat_clmobs(i)+90)-minlat)==0) then
          longxy_obs(i) = 1
          latixy_obs(i) = 1
       else if(((lon_clmobs(i)+180)-minlon)==0) then
          longxy_obs(i) = 1
          latixy_obs(i) = ceiling(((lat_clmobs(i)+90)-minlat)*nj/(maxlat-minlat))
       else if(((lat_clmobs(i)+90)-minlat)==0) then
          longxy_obs(i) = ceiling(((lon_clmobs(i)+180)-minlon)*ni/(maxlon-minlon))
          latixy_obs(i) = 1
       endif
    end do

  end subroutine domain_def_clm

  subroutine get_interp_idx(lon_clmobs, lat_clmobs, dim_obs, longxy_obs_floor, latixy_obs_floor)

    USE domainMod, ONLY: ldomain

    implicit none
    real, intent(in) :: lon_clmobs(:)
    real, intent(in) :: lat_clmobs(:)
    integer, intent(in) :: dim_obs
    integer, allocatable, intent(inout) :: longxy_obs_floor(:)
    integer, allocatable, intent(inout) :: latixy_obs_floor(:)
    integer :: i, ni, nj, ier
    real :: minlon, minlat, maxlon, maxlat
    real(r8), pointer :: lon(:)
    real(r8), pointer :: lat(:)

    lon => ldomain%lonc
    lat => ldomain%latc
    ni  = ldomain%ni
    nj  = ldomain%nj

    minlon = MINVAL(lon(:) + 180)
    maxlon = MAXVAL(lon(:) + 180)
    minlat = MINVAL(lat(:) + 90)
    maxlat = MAXVAL(lat(:) + 90)

    if(allocated(longxy_obs_floor)) deallocate(longxy_obs_floor)
    allocate(longxy_obs_floor(dim_obs), stat=ier)
    if(allocated(latixy_obs_floor)) deallocate(latixy_obs_floor)
    allocate(latixy_obs_floor(dim_obs), stat=ier)

    do i = 1, dim_obs
       if(((lon_clmobs(i)+180)-minlon)/=0 .and. ((lat_clmobs(i)+90)-minlat)/=0) then
          longxy_obs_floor(i) = floor(((lon_clmobs(i)+180)-minlon)*ni/(maxlon-minlon))
          latixy_obs_floor(i) = floor(((lat_clmobs(i)+ 90)-minlat)*nj/(maxlat-minlat))
       else if(((lon_clmobs(i)+180)-minlon)==0 .and. ((lat_clmobs(i)+90)-minlat)==0) then
          longxy_obs_floor(i) = 1
          latixy_obs_floor(i) = 1
       else if(((lon_clmobs(i)+180)-minlon)==0) then
          longxy_obs_floor(i) = 1
          latixy_obs_floor(i) = floor(((lat_clmobs(i)+90)-minlat)*nj/(maxlat-minlat))
       else if(((lat_clmobs(i)+90)-minlat)==0) then
          longxy_obs_floor(i) = floor(((lon_clmobs(i)+180)-minlon)*ni/(maxlon-minlon))
          latixy_obs_floor(i) = 1
       endif
    end do

  end subroutine get_interp_idx

#if defined CLMSA
  subroutine init_n_domains_clm(n_domains_p)

    use decompMod, only : get_proc_bounds
    use clm_varcon      , only : ispval
    use ColumnType , only : col

    implicit none

    integer, intent(out) :: n_domains_p
    integer :: domain_p
    integer :: begg, endg
    integer :: begc, endc
    integer :: g, c, cc

    call get_proc_bounds(begg=begg, endg=endg, begc=begc, endc=endc)

    ! SIF-only DA: one local domain per SIF gridcell
    if (clmupdate_sif/=0 .and. clmupdate_tws/=1 .and. clmupdate_swc==0 .and. clmupdate_texture==0) then
      n_domains_p = num_sif_g
      return
    end if

    if(clmupdate_swc==1) then
      if(clmstatevec_allcol==1) then
        n_domains_p = endc - begc + 1
      else
        n_domains_p = endg - begg + 1
      end if
    else
      n_domains_p = endg - begg + 1
    end if

    NOGRACE: if (clmupdate_tws/=1) then

    IF (allocated(state_loc2clm_c_p)) deallocate(state_loc2clm_c_p)
    allocate(state_loc2clm_c_p(n_domains_p))
    do domain_p=1,n_domains_p
      state_loc2clm_c_p(domain_p) = ispval
    end do

    if(clmstatevec_only_active == 1) then

      n_domains_p = 0
      domain_p = 0

      if(clmstatevec_allcol == 1) then
        do c=clm_begc,clm_endc
          if(col%hydrologically_active(c)) then
            domain_p = domain_p + 1
            n_domains_p = n_domains_p + 1
            state_loc2clm_c_p(domain_p) = c
          end if
        end do
      else
        do g = clm_begg,clm_endg
          do cc = 1,clm_statevecsize
            if (col%gridcell(state_pdaf2clm_c_p(cc)) == g) then
              domain_p = domain_p + 1
              n_domains_p = n_domains_p + 1
              state_loc2clm_c_p(domain_p) = state_pdaf2clm_c_p(cc)
              exit
            end if
          end do
        end do
      end if

    else

      if(clmstatevec_allcol == 1) then
        do domain_p=1,n_domains_p
          state_loc2clm_c_p(domain_p) = clm_begc + domain_p - 1
        end do
      else
        do domain_p=1,n_domains_p
          state_loc2clm_c_p(domain_p) = clm_begg + domain_p - 1
        end do
      end if

    end if

    else NOGRACE

      n_domains_p = num_hactiveg

    end if NOGRACE

  end subroutine init_n_domains_clm


  subroutine init_dim_l_clm(domain_p, dim_l)
    use clm_varpar   , only : nlevsoi
    use ColumnType , only : col

    implicit none

    integer, intent(in)  :: domain_p
    integer, intent(out) :: dim_l
    integer              :: nshift

    integer :: g, i, count

    nshift = 0
    dim_l  = 0

    if(clmupdate_swc==1) then
      if(clmstatevec_only_active == 1) then
        dim_l  = min(nlevsoi, clmstatevec_max_layer, col%nbedrock(state_loc2clm_c_p(domain_p)))
        nshift = min(nlevsoi, clmstatevec_max_layer, col%nbedrock(state_loc2clm_c_p(domain_p)))
      else
        dim_l  = nlevsoi
        nshift = nlevsoi
      end if
    endif

    if(clmupdate_swc==2) then
      error stop "Not implemented: clmupdate_swc.eq.2"
    endif

    if(clmupdate_texture==1) then
      dim_l = 2*nlevsoi + nshift
    endif

    if(clmupdate_texture==2) then
      dim_l = 3*nlevsoi + nshift
    endif

    if (clmupdate_tws==1) then
      dim_l = 0
      g = hactiveg_levels(domain_p,1)

      select case(state_setup)
      case(0)
        do i = 1,nlevsoi
          do count = 1, num_layer(i)
            if (g==hactiveg_levels(count,i)) dim_l = dim_l+1
          end do
        end do
        dim_l = dim_l+2
        if (clm_varsize_tws(5)/=0) dim_l = dim_l+1

      case(1)
        dim_l=1

      case(2)
        dim_l=2
        do count = 1, num_layer(4)
          if (g==hactiveg_levels(count,4)) dim_l = dim_l+1
        end do
        do count = 1, num_layer(13)
          if (g==hactiveg_levels(count,13)) dim_l = dim_l+1
        end do

      case default
        error stop "Unsupported state_setup"
      end select
    endif

    !=========================================================================
    ! extend dim_l for SIF state variables (leafc, + leafn for clmupdate_sif=1)
    !
    ! SIF adds n_sif_vars values per local domain (gridcell): leafc (and leafn).
    ! They are appended at positions dim_l+1 and dim_l+2 of the extended
    ! local state vector, AFTER all TWS/SWC slots.
    !
    ! IMPORTANT dim_l conflict fix:
    ! TWS state_setup=0 uses state_l(dim_l-1) and state_l(dim_l) for
    ! snow and surface water. TWS state_setup=2 uses state_l(dim_l) for snow.
    ! After adding SIF, the TWS part ends at tws_dim_l = dim_l - n_sif_vars.
    ! The g2l/l2g routines use tws_dim_l for all TWS slots and put the SIF
    ! slots at tws_dim_l+1 (leafc) and tws_dim_l+2 (leafn, case 1 only).
    ! See the g2l_state_clm and l2g_state_clm routines below.
    !=========================================================================
    if (clmupdate_sif/=0) then
      dim_l = dim_l + n_sif_vars   ! leafc (+ leafn for clmupdate_sif=1)
    end if
    !=========================================================================

  end subroutine init_dim_l_clm


  subroutine g2l_state_clm(domain_p, dim_p, state_p, dim_l, state_l)

    use ColumnType , only : col

    implicit none

    INTEGER, INTENT(in)  :: domain_p
    INTEGER, INTENT(in)  :: dim_p
    INTEGER, INTENT(in)  :: dim_l
    REAL, TARGET, INTENT(in)  :: state_p(dim_p)
    REAL, TARGET, INTENT(out) :: state_l(dim_l)

    INTEGER :: i, sub, g, j
    !=========================================================================
    !  declare j_sif, g_sif, tws_dim_l for SIF extraction
    ! tws_dim_l is the effective dim_l seen by the TWS code — it excludes
    ! the 2 SIF slots appended at the end when clmupdate_sif=1.
    !=========================================================================
    INTEGER :: j_sif, tws_dim_l
    !=========================================================================

    ! Compute tws_dim_l: strip the SIF extension so TWS indexing is unchanged
    if (clmupdate_sif/=0) then
      tws_dim_l = dim_l - n_sif_vars
    else
      tws_dim_l = dim_l
    end if

    NOGRACE: if (clmupdate_tws/=1) then
    if (clmupdate_swc/=0 .or. clmupdate_texture/=0) then
      DO i = 1, tws_dim_l
        state_l(i) = state_p(state_clm2pdaf_p(state_loc2clm_c_p(domain_p),i))
      END DO
    end if
    else NOGRACE

      if (clm_varsize_tws(5)/=0) then
        sub=3
      else
        sub=2
      end if

      select case (state_setup)
      case(0)
        g = hactiveg_levels(domain_p,1)
        do i = 1, tws_dim_l-sub
          do j = 1, num_layer(i)
            if (g==hactiveg_levels(j,i)) then
              if (i == 1) then
                state_l(i) = state_p(j)
              else
                state_l(i) = state_p(j + sum(num_layer(1:i-1)))
              end if
            end if
          end do
        end do
        do j = 1, num_layer(1)
          if (g==hactiveg_levels(j,1)) then
            if (sub==3) then
              state_l(tws_dim_l-2) = state_p(j + sum(clm_varsize_tws(1:2)))
              state_l(tws_dim_l-1) = state_p(j + sum(clm_varsize_tws(1:3)))
              state_l(tws_dim_l)   = state_p(j + sum(clm_varsize_tws(1:4)))
            else
              state_l(tws_dim_l-1) = state_p(j + sum(clm_varsize_tws(1:2)))
              state_l(tws_dim_l)   = state_p(j + sum(clm_varsize_tws(1:3)))
            end if
          end if
        end do

      case(1)
        g = hactiveg_levels(domain_p,1)
        do j = 1, num_layer(1)
          if (g==hactiveg_levels(j,1)) state_l(1) = state_p(j)
        end do

      case(2)
        g = hactiveg_levels(domain_p,1)
        do j = 1, num_layer(1)
          if (g==hactiveg_levels(j,1)) then
            state_l(1)         = state_p(j)
            state_l(tws_dim_l) = state_p(j + sum(clm_varsize_tws(1:3)))
          end if
        end do
        if (tws_dim_l>=3) then
          do j = 1, num_layer(4)
            if (g==hactiveg_levels(j,4)) state_l(2) = state_p(j + clm_varsize_tws(1))
          end do
        end if
        if (tws_dim_l>=4) then
          do j = 1, num_layer(13)
            if (g==hactiveg_levels(j,13)) state_l(3) = state_p(j + sum(clm_varsize_tws(1:2)))
          end do
        end if

      case default
        error stop "Unsupported state_setup"
      end select

    end if NOGRACE

    !=========================================================================
    !  extract SIF leafc (tws_dim_l+1) and leafn (tws_dim_l+2, case 1) from state_p
    ! These slots are appended AFTER all TWS/SWC slots (indices tws_dim_l+1
    ! and tws_dim_l+2 = dim_l-1 and dim_l respectively).
    !=========================================================================
    if (clmupdate_sif/=0) then
      j_sif = sif_index_of_domain(domain_p)
      if (j_sif > 0) then
        ! tws_dim_l+1 = leafc slot, tws_dim_l+2 = leafn slot (case 1 only)
        state_l(tws_dim_l+1) = state_p(clm_sif_offset + j_sif)
        if (n_sif_vars == 2) &
          state_l(tws_dim_l+2) = state_p(clm_sif_offset + num_sif_g + j_sif)
      else
        ! domain without vegetation (only possible with SWC domains): no SIF update
        state_l(tws_dim_l+1:dim_l) = 0.0
      end if
    end if
    !=========================================================================

  end subroutine g2l_state_clm


  subroutine l2g_state_clm(domain_p, dim_l, state_l, dim_p, state_p)

    use ColumnType , only : col

    implicit none

    INTEGER, INTENT(in)    :: domain_p
    INTEGER, INTENT(in)    :: dim_l
    INTEGER, INTENT(in)    :: dim_p
    REAL, TARGET, INTENT(in)    :: state_l(dim_l)
    REAL, TARGET, INTENT(inout) :: state_p(dim_p)

    INTEGER :: i, sub, j, g
    !=========================================================================
    ! declare j_sif, g_sif, tws_dim_l for SIF write-back.
    !
    ! tws_dim_l = dim_l - 2 when SIF is active: strips the two SIF slots
    ! (leafc at dim_l-1, leafn at dim_l) so the TWS indexing is unchanged.
    ! The SWC NOGRACE path also uses tws_dim_l so it does not overwrite
    ! the SIF slots.
    !=========================================================================
    INTEGER :: j_sif, tws_dim_l
    !=========================================================================

    ! Compute tws_dim_l once for both NOGRACE paths and the TWS select case
    if (clmupdate_sif/=0) then
      tws_dim_l = dim_l - n_sif_vars
    else
      tws_dim_l = dim_l
    end if

    ! -------------------------------------------------------------------------
    ! SWC / non-TWS path (NOGRACE = .TRUE. when clmupdate_tws==0)
    ! Uses tws_dim_l to avoid stomping on SIF slots at the end of state_l.
    ! -------------------------------------------------------------------------
    NOGRACE: if (clmupdate_tws==0) then
    if (clmupdate_swc/=0 .or. clmupdate_texture/=0) then
      DO i = 1, tws_dim_l
        state_p(state_clm2pdaf_p(state_loc2clm_c_p(domain_p),i)) = state_l(i)
      END DO
    end if
    else NOGRACE

    ! -------------------------------------------------------------------------
    ! TWS path: all dim_l references inside the select case replaced by
    ! tws_dim_l so that the snow/surface-water tail slots are correct even
    ! when SIF has extended dim_l by 2.
    ! -------------------------------------------------------------------------
      if (clm_varsize_tws(5)/=0) then
        sub=3
      else
        sub=2
      end if

      select case (state_setup)
      case(0)
        ! Soil layers: 1 .. tws_dim_l-sub
        g = hactiveg_levels(domain_p,1)
        do i = 1, tws_dim_l-sub
          do j = 1, num_layer(i)
            if (g==hactiveg_levels(j,i)) then
              if (i == 1) then
                state_p(j) = state_l(i)
              else
                state_p(j + sum(num_layer(1:i-1))) = state_l(i)
              end if
            end if
          end do
        end do
        ! Snow / surface water tail: tws_dim_l-1 and tws_dim_l
        do j = 1, num_layer(1)
          if (g==hactiveg_levels(j,1)) then
            if (sub==3) then
              state_p(j + sum(clm_varsize_tws(1:2))) = state_l(tws_dim_l-2)
              state_p(j + sum(clm_varsize_tws(1:3))) = state_l(tws_dim_l-1)
              state_p(j + sum(clm_varsize_tws(1:4))) = state_l(tws_dim_l)
            else
              state_p(j + sum(clm_varsize_tws(1:2))) = state_l(tws_dim_l-1)
              state_p(j + sum(clm_varsize_tws(1:3))) = state_l(tws_dim_l)
            end if
          end if
        end do

      case(1)
        ! Single TWS value at slot 1 — no tail slots, no conflict
        g = hactiveg_levels(domain_p,1)
        do j = 1, num_layer(1)
          if (g==hactiveg_levels(j,1)) state_p(j) = state_l(1)
        end do

      case(2)
        ! Aggregated SM + snow: snow is at tws_dim_l (not dim_l)
        g = hactiveg_levels(domain_p,1)
        do j = 1, num_layer(1)
          if (g==hactiveg_levels(j,1)) then
            state_p(j) = state_l(1)
            state_p(j + sum(clm_varsize_tws(1:3))) = state_l(tws_dim_l)
          end if
        end do
        do j = 1, num_layer(4)
          if (g==hactiveg_levels(j,4)) state_p(j + clm_varsize_tws(1)) = state_l(2)
        end do
        do j = 1, num_layer(13)
          if (g==hactiveg_levels(j,13)) state_p(j + sum(clm_varsize_tws(1:2))) = state_l(3)
        end do

      case default
        error stop "Unsupported state_setup"
      end select

    endif NOGRACE

    !=========================================================================
    ! write back BOTH SIF slots
    !   state_l(tws_dim_l+1) = leafc → state_p(clm_sif_offset + j_sif)
    !   state_l(tws_dim_l+2) = leafn → state_p(clm_sif_offset + num_sif_g + j_sif)  (case 1)
    !
    ! dim_l-1 and dim_l are always the two SIF slots regardless of TWS
    ! state_setup, because init_dim_l_clm appends them last.
    !=========================================================================
    if (clmupdate_sif/=0) then
      j_sif = sif_index_of_domain(domain_p)
      if (j_sif > 0) then
        state_p(clm_sif_offset + j_sif) = state_l(tws_dim_l+1)                 ! leafc
        if (n_sif_vars == 2) &
          state_p(clm_sif_offset + num_sif_g + j_sif) = state_l(tws_dim_l+2)   ! leafn
      end if
    end if
    !=========================================================================

  end subroutine l2g_state_clm


  !> Gridcell index g of local analysis domain domain_p, for every state setup
  integer function gridcell_of_domain(domain_p)
    use ColumnType, only : col
    implicit none
    integer, intent(in) :: domain_p

    if (clmupdate_tws==1) then
      gridcell_of_domain = hactiveg_levels(domain_p, 1)              ! TWS domains = TWS gridcells
    else if (clmupdate_swc==0 .and. clmupdate_texture==0) then
      gridcell_of_domain = sif_gridcells(domain_p)                    ! SIF-only domains
    else if (clmstatevec_allcol==0 .and. clmstatevec_only_active==0) then
      gridcell_of_domain = state_loc2clm_c_p(domain_p)                ! SWC: holds the gridcell index
    else
      gridcell_of_domain = col%gridcell(state_loc2clm_c_p(domain_p))  ! SWC: holds a column index
    end if
  end function gridcell_of_domain


  !> Position of the gridcell of local domain domain_p in the SIF block (0 = none)
  integer function sif_index_of_domain(domain_p)
    implicit none
    integer, intent(in) :: domain_p
    integer :: g

    if (clmupdate_tws/=1 .and. clmupdate_swc==0 .and. clmupdate_texture==0) then
      sif_index_of_domain = domain_p                    ! SIF-only: domains = SIF gridcells
      return
    end if
    g = gridcell_of_domain(domain_p)
    if (g >= clm_begg .and. g <= clm_endg) then
      sif_index_of_domain = sif_idx_of_g(g)
    else
      sif_index_of_domain = 0
    end if
  end function sif_index_of_domain
#endif

end module enkf_clm_mod
