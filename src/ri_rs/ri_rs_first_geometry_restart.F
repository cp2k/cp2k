!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Restart file of the RI-RS grid and the AUTO_RI basis of the first geometry of a run
!>        (RI_RS_RPA and DFT%XC%HF%RI_RS): a later run that reads it uses the same grid and RI
!>        basis, so that its energies, forces and stress belong to the same energy surface.
! **************************************************************************************************
MODULE ri_rs_first_geometry_restart
   USE auto_ri_types,                   ONLY: auto_ri_type
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE kinds,                           ONLY: default_path_length,&
                                              default_string_length
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE ri_rs_types,                     ONLY: ri_rs_env,&
                                              ri_rs_first_geometry_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_first_geometry_restart'

   PUBLIC :: discard_auto_ri_basis_of_first_geometry, grid_and_auto_ri_from_first_geometry, &
             store_grid_and_auto_ri_of_first_geometry, auto_ri_basis_from_first_geometry, &
             store_auto_ri_basis_of_first_geometry

CONTAINS

! **************************************************************************************************
!> \brief MD or optimisation: gives ri_rs and auto_ri the RI-RS grid (relative to the atoms), the
!>        AUTO_RI basis and the computation of d_lP of the first geometry, if they are available.
!>        At the first geometry of a run they are read from the restart file of an earlier run,
!>        if RESTART_FILE_NAME is given. Forces and stress do not contain the change of the grid
!>        or of the RI basis with the geometry, so all geometries use the same ones.
!> \param first_geometry data of the first geometry
!> \param ri_rs RI-RS environment of this geometry, before the grid is set up
!> \param auto_ri AUTO_RI basis of this geometry, before it is generated
!> \param restart_file_name RESTART_FILE_NAME of the input, read if the data are not available
!> \param forces_in_this_geometry this geometry computes forces or the stress (screening of d_lP)
!> \param particle_set atoms of the run
!> \param para_env ranks of the run
! **************************************************************************************************
   SUBROUTINE grid_and_auto_ri_from_first_geometry(first_geometry, ri_rs, auto_ri, &
                                                   restart_file_name, &
                                                   forces_in_this_geometry, particle_set, para_env)
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      CHARACTER(LEN=*), INTENT(IN)                       :: restart_file_name
      LOGICAL, INTENT(IN)                                :: forces_in_this_geometry
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(mp_para_env_type), POINTER                    :: para_env

      IF (.NOT. first_geometry%available .AND. LEN_TRIM(restart_file_name) > 0) THEN
         CALL read_first_geometry_restart_file(first_geometry, TRIM(restart_file_name), &
                                               particle_set, para_env)
         IF (auto_ri%enabled .AND. .NOT. ALLOCATED(first_geometry%U_Pp_atom)) THEN
            CPABORT("RESTART_FILE_NAME: the file was written without AUTO_RI")
         END IF
      END IF
      ! energies without forces (line searches, finite differences) screen d_lP as the forces
      first_geometry%forces_in_run = first_geometry%forces_in_run .OR. forces_in_this_geometry
      ri_rs%forces_in_run = first_geometry%forces_in_run
      ri_rs%use_grid_and_ri_of_first_geometry = first_geometry%available
      CALL auto_ri_basis_from_first_geometry(first_geometry, ri_rs, auto_ri)
      IF (.NOT. first_geometry%available) RETURN
      ri_rs%atomic_grids = first_geometry%atomic_grids
      ALLOCATE (ri_rs%fractional_grid_first_geometry, SOURCE=first_geometry%fractional_grid)
      ri_rs%d_lP_by_quadrature = first_geometry%d_lP_by_quadrature
      ri_rs%fit_domain_of_first_geometry = first_geometry%fit_domain_available
      ri_rs%fit_on_all_grid_points = first_geometry%fit_on_all_grid_points

   END SUBROUTINE grid_and_auto_ri_from_first_geometry

! **************************************************************************************************
!> \brief Gives auto_ri the stored AUTO_RI contraction U^A of the first geometry and sets
!>        ri_rs%use_auto_ri_of_first_geometry
!> \param first_geometry data of the first geometry
!> \param ri_rs RI-RS environment of this geometry
!> \param auto_ri AUTO_RI basis of this geometry, before it is generated
! **************************************************************************************************
   SUBROUTINE auto_ri_basis_from_first_geometry(first_geometry, ri_rs, auto_ri)
      TYPE(ri_rs_first_geometry_type), INTENT(IN)        :: first_geometry
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri

      ! not allocated without AUTO_RI, and after discard_auto_ri_basis_of_first_geometry
      ri_rs%use_auto_ri_of_first_geometry = ALLOCATED(first_geometry%U_Pp_atom)
      IF (.NOT. ri_rs%use_auto_ri_of_first_geometry) RETURN
      ALLOCATE (auto_ri%sizes_opt_RI, SOURCE=first_geometry%sizes_opt_RI)
      ALLOCATE (auto_ri%sizes_ref_RI, SOURCE=first_geometry%sizes_ref_RI)
      ALLOCATE (auto_ri%U_Pp_atom, SOURCE=first_geometry%U_Pp_atom)
      ALLOCATE (auto_ri%U_Pp_atom_offset, SOURCE=first_geometry%U_Pp_atom_offset)

   END SUBROUTINE auto_ri_basis_from_first_geometry

! **************************************************************************************************
!> \brief First geometry of an MD or optimisation: keeps its RI-RS grid, AUTO_RI basis and
!>        computation of d_lP for all later geometries (grid_and_auto_ri_from_first_geometry) and
!>        writes them to <PROJECT>-<method>.restart for later runs (RESTART_FILE_NAME); nothing if
!>        the data are already available (later geometry, or read from a restart file). After
!>        discard_auto_ri_basis_of_first_geometry only the AUTO_RI basis is stored and written.
!> \param first_geometry data of the first geometry, filled here if not yet available
!> \param ri_rs RI-RS environment of the first geometry
!> \param auto_ri AUTO_RI basis of the first geometry
!> \param particle_set atoms of the run, for the element of each atom in the file
!> \param para_env ranks of the run; the source rank writes the file
!> \param method RI_RS_RPA or HF_RI_RS, part of the file name
! **************************************************************************************************
   SUBROUTINE store_grid_and_auto_ri_of_first_geometry(first_geometry, ri_rs, auto_ri, &
                                                       particle_set, &
                                                       para_env, method)
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(mp_para_env_type), POINTER                    :: para_env
      CHARACTER(LEN=*), INTENT(IN)                       :: method

      LOGICAL                                            :: auto_ri_basis_is_new, fit_domain_is_new, &
                                                            grid_is_new

      grid_is_new = .NOT. first_geometry%available
      auto_ri_basis_is_new = auto_ri%enabled .AND. .NOT. ALLOCATED(first_geometry%U_Pp_atom)
      IF (grid_is_new) THEN
         first_geometry%atomic_grids = ri_rs%atomic_grids
         ! the index of a grid point changes with the spatial order of the atoms: input order
         ALLOCATE (first_geometry%fractional_grid(3, ri_rs%n_grid_points))
         first_geometry%fractional_grid(:, ri_rs%grid_point_input_order) = &
            MATMUL(ri_rs%cell%h_inv, ri_rs%grid_points)
         first_geometry%d_lP_by_quadrature = ri_rs%d_lP_by_quadrature
         first_geometry%available = .TRUE.
      END IF
      fit_domain_is_new = .NOT. first_geometry%fit_domain_available
      first_geometry%fit_domain_available = .TRUE.
      first_geometry%fit_on_all_grid_points = ri_rs%fit_on_all_grid_points
      CALL store_auto_ri_basis_of_first_geometry(first_geometry, auto_ri)
      IF ((grid_is_new .OR. auto_ri_basis_is_new .OR. fit_domain_is_new) .AND. &
          para_env%is_source()) THEN
         CALL write_first_geometry_restart_file(first_geometry, particle_set, method)
      END IF

   END SUBROUTINE store_grid_and_auto_ri_of_first_geometry

! **************************************************************************************************
!> \brief Stores the AUTO_RI contraction U^A of the first geometry for all later geometries, if
!>        AUTO_RI is used and none is stored yet
!> \param first_geometry data of the first geometry
!> \param auto_ri AUTO_RI basis of the first geometry
! **************************************************************************************************
   SUBROUTINE store_auto_ri_basis_of_first_geometry(first_geometry, auto_ri)
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri

      IF (.NOT. auto_ri%enabled .OR. ALLOCATED(first_geometry%U_Pp_atom)) RETURN
      ALLOCATE (first_geometry%sizes_opt_RI, SOURCE=auto_ri%sizes_opt_RI)
      ALLOCATE (first_geometry%sizes_ref_RI, SOURCE=auto_ri%sizes_ref_RI)
      ALLOCATE (first_geometry%U_Pp_atom, SOURCE=auto_ri%U_Pp_atom)
      ALLOCATE (first_geometry%U_Pp_atom_offset, SOURCE=auto_ri%U_Pp_atom_offset)

   END SUBROUTINE store_auto_ri_basis_of_first_geometry

! **************************************************************************************************
!> \brief Removes the AUTO_RI basis from the data of the first geometry, which keep the RI-RS
!>        grid: the next setup of this geometry builds the AUTO_RI basis again, and
!>        store_grid_and_auto_ri_of_first_geometry stores it
!>        (DFT%XC%HF%RI_RS%AUTO_RI%REBUILD_INTERVAL)
!> \param first_geometry data of the first geometry
! **************************************************************************************************
   SUBROUTINE discard_auto_ri_basis_of_first_geometry(first_geometry)
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry

      IF (.NOT. ALLOCATED(first_geometry%U_Pp_atom)) RETURN
      DEALLOCATE (first_geometry%sizes_opt_RI, first_geometry%sizes_ref_RI, &
                  first_geometry%U_Pp_atom, first_geometry%U_Pp_atom_offset)

   END SUBROUTINE discard_auto_ri_basis_of_first_geometry

! **************************************************************************************************
!> \brief Writes <PROJECT>-<method>.restart: the RI-RS grid points relative to their atoms in bohr
!>        and as fractional coordinates, the computation of d_lP, whether the run computes forces
!>        or stress (screening of d_lP) and the AUTO_RI contraction of the first geometry of the
!>        run.
!> \param first_geometry RI-RS grid, computation of d_lP and AUTO_RI contraction
!> \param particle_set atoms of the run, for the element of each atom
!> \param method RI_RS_RPA or HF_RI_RS, part of the file name
! **************************************************************************************************
   SUBROUTINE write_first_geometry_restart_file(first_geometry, particle_set, method)
      TYPE(ri_rs_first_geometry_type), INTENT(IN)        :: first_geometry
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      CHARACTER(LEN=*), INTENT(IN)                       :: method

      CHARACTER(LEN=default_path_length)                 :: file_name
      INTEGER                                            :: i_atom, n_atom, unit_nr
      TYPE(cp_logger_type), POINTER                      :: logger

      logger => cp_get_default_logger()
      file_name = TRIM(logger%iter_info%project_name)//"-"//method//".restart"
      CALL open_file(file_name=TRIM(file_name), file_status="REPLACE", file_action="WRITE", &
                     unit_number=unit_nr)
      n_atom = SIZE(first_geometry%atomic_grids)
      WRITE (unit_nr, '(A)') &
         "# RI-RS restart: RI-RS grid, computation of d_lP and AUTO_RI contraction"
      WRITE (unit_nr, '(A,1X,I0)') "NATOM", n_atom
      WRITE (unit_nr, '(A,1X,L1)') "D_LP_BY_QUADRATURE", first_geometry%d_lP_by_quadrature
      WRITE (unit_nr, '(A,1X,L1)') "FORCES_IN_RUN", first_geometry%forces_in_run
      DO i_atom = 1, n_atom
         WRITE (unit_nr, '(A,1X,I0,1X,A)') "ATOM_GRID_POINTS_BOHR", &
            SIZE(first_geometry%atomic_grids(i_atom)%raw_points, 2), &
            TRIM(particle_set(i_atom)%atomic_kind%element_symbol)
         WRITE (unit_nr, '(3ES26.17E3)') first_geometry%atomic_grids(i_atom)%raw_points
      END DO
      WRITE (unit_nr, '(A,1X,I0)') "FRACTIONAL_GRID_POINTS", SIZE(first_geometry%fractional_grid, 2)
      WRITE (unit_nr, '(3ES26.17E3)') first_geometry%fractional_grid
      IF (ALLOCATED(first_geometry%U_Pp_atom)) THEN
         WRITE (unit_nr, '(A,1X,I0)') "AUTO_RI_CONTRACTION", SIZE(first_geometry%U_Pp_atom)
         WRITE (unit_nr, '(3(1X,I0))') (first_geometry%sizes_opt_RI(i_atom), &
                                        first_geometry%sizes_ref_RI(i_atom), &
                                        first_geometry%U_Pp_atom_offset(i_atom), i_atom=1, n_atom)
         WRITE (unit_nr, '(3ES26.17E3)') first_geometry%U_Pp_atom
      ELSE
         WRITE (unit_nr, '(A,1X,I0)') "AUTO_RI_CONTRACTION", 0
      END IF
      WRITE (unit_nr, '(A,1X,L1)') "FIT_ON_ALL_GRID_POINTS", first_geometry%fit_on_all_grid_points
      CALL close_file(unit_number=unit_nr)

   END SUBROUTINE write_first_geometry_restart_file

! **************************************************************************************************
!> \brief Reads the file of write_first_geometry_restart_file on the source rank and broadcasts
!>        its content. The fractional coordinates of the file fix the periodic image of every
!>        grid point, as for the later geometries of one run.
!> \param first_geometry receives RI-RS grid, computation of d_lP and AUTO_RI contraction
!> \param file_name RESTART_FILE_NAME of RI_RS_RPA or of HF%RI_RS
!> \param particle_set atoms of this run
!> \param para_env ranks that receive the content
! **************************************************************************************************
   SUBROUTINE read_first_geometry_restart_file(first_geometry, file_name, particle_set, para_env)
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      CHARACTER(LEN=*), INTENT(IN)                       :: file_name
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CHARACTER(LEN=default_string_length)               :: element, label, record
      INTEGER                                            :: i_atom, io_status, n_atom, &
                                                            n_atom_in_file, n_contraction, n_grid, &
                                                            unit_nr
      INTEGER, ALLOCATABLE                               :: n_grid_of_atom(:), RI_sizes(:, :)

      n_atom = SIZE(particle_set)
      ALLOCATE (n_grid_of_atom(n_atom), RI_sizes(3, n_atom), first_geometry%atomic_grids(n_atom))
      RI_sizes(:, :) = 0
      IF (para_env%is_source()) THEN
         CALL open_file(file_name=file_name, file_status="OLD", file_action="READ", &
                        unit_number=unit_nr)
         READ (unit_nr, *)
         READ (unit_nr, *) label, n_atom_in_file
         IF (n_atom_in_file /= n_atom) THEN
            CPABORT("RI-RS restart file "//file_name//": other number of atoms")
         END IF
         READ (unit_nr, *) label, first_geometry%d_lP_by_quadrature
         READ (unit_nr, *) label, first_geometry%forces_in_run
         DO i_atom = 1, n_atom
            READ (unit_nr, *) label, n_grid_of_atom(i_atom), element
            IF (TRIM(element) /= TRIM(particle_set(i_atom)%atomic_kind%element_symbol)) THEN
               CPABORT("RI-RS restart file "//file_name//": other elements or order")
            END IF
            ALLOCATE (first_geometry%atomic_grids(i_atom)%raw_points(3, n_grid_of_atom(i_atom)))
            READ (unit_nr, *) first_geometry%atomic_grids(i_atom)%raw_points
         END DO
         READ (unit_nr, *) label, n_grid
         IF (n_grid /= SUM(n_grid_of_atom)) THEN
            CALL cp_abort(__LOCATION__, "RI-RS restart file "//file_name// &
                          ": numbers of grid points differ")
         END IF
         ALLOCATE (first_geometry%fractional_grid(3, n_grid))
         READ (unit_nr, *) first_geometry%fractional_grid
         READ (unit_nr, *) label, n_contraction
         IF (n_contraction > 0) THEN
            ALLOCATE (first_geometry%U_Pp_atom(n_contraction))
            READ (unit_nr, *) RI_sizes
            READ (unit_nr, *) first_geometry%U_Pp_atom
         END IF
         ! not in the restart files of older CP2K versions: chosen again
         READ (unit_nr, '(A)', IOSTAT=io_status) record
         first_geometry%fit_domain_available = .NOT. IS_IOSTAT_END(io_status)
         first_geometry%fit_on_all_grid_points = .FALSE.
         IF (first_geometry%fit_domain_available) THEN
            IF (io_status == 0) READ (record, *, IOSTAT=io_status) label, &
               first_geometry%fit_on_all_grid_points
            IF (io_status /= 0 .OR. label /= "FIT_ON_ALL_GRID_POINTS") THEN
               CALL cp_abort(__LOCATION__, "RI-RS restart file "//file_name// &
                             ": FIT_ON_ALL_GRID_POINTS cannot be read")
            END IF
         END IF
         CALL close_file(unit_number=unit_nr)
      END IF

      CALL para_env%bcast(first_geometry%d_lP_by_quadrature)
      CALL para_env%bcast(first_geometry%forces_in_run)
      CALL para_env%bcast(first_geometry%fit_domain_available)
      CALL para_env%bcast(first_geometry%fit_on_all_grid_points)
      CALL para_env%bcast(n_grid_of_atom)
      CALL para_env%bcast(n_grid)
      CALL para_env%bcast(n_contraction)
      CALL para_env%bcast(RI_sizes)
      IF (.NOT. para_env%is_source()) THEN
         DO i_atom = 1, n_atom
            ALLOCATE (first_geometry%atomic_grids(i_atom)%raw_points(3, n_grid_of_atom(i_atom)))
         END DO
         ALLOCATE (first_geometry%fractional_grid(3, n_grid))
         IF (n_contraction > 0) ALLOCATE (first_geometry%U_Pp_atom(n_contraction))
      END IF
      DO i_atom = 1, n_atom
         first_geometry%atomic_grids(i_atom)%npts = n_grid_of_atom(i_atom)
         CALL para_env%bcast(first_geometry%atomic_grids(i_atom)%raw_points)
      END DO
      CALL para_env%bcast(first_geometry%fractional_grid)
      IF (n_contraction > 0) THEN
         CALL para_env%bcast(first_geometry%U_Pp_atom)
         ALLOCATE (first_geometry%sizes_opt_RI, SOURCE=RI_sizes(1, :))
         ALLOCATE (first_geometry%sizes_ref_RI, SOURCE=RI_sizes(2, :))
         ALLOCATE (first_geometry%U_Pp_atom_offset, SOURCE=RI_sizes(3, :))
      END IF
      first_geometry%available = .TRUE.

   END SUBROUTINE read_first_geometry_restart_file

END MODULE ri_rs_first_geometry_restart
