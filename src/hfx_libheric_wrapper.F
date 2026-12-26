!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Interface to the libheric library, or stubs if CP2K is compiled without it
! **************************************************************************************************
MODULE hfx_libheric_wrapper
   USE hfx_types, ONLY: hfx_libheric_basis_type
#if defined(__LIBHERIC)
   USE libheric_interface, ONLY: hfx_libheric_atom_quartet => atom_quartet_type, &
                                 hfx_libheric_acc_kind => acc_kind, &
                                 hfx_libheric_acc_device => acc_device, &
                                 hfx_libheric_initialize => libheric_initialize, &
                                 hfx_libheric_release => libheric_release, &
                                 hfx_libheric_query_accelerator_devices => query_accelerator_devices, &
                                 hfx_libheric_allocate_accelerator_contexts => create_accelerator_contexts, &
                                 hfx_libheric_free_accelerator_contexts => free_accelerator_contexts, &
                                 hfx_libheric_is_functional => accelerator_context_is_functional, &
                                 hfx_libheric_set_potential_operator => &
                                 accelerator_context_set_potential_operator, &
                                 hfx_libheric_set_quartet_class => accelerator_context_set_quartet_class, &
                                 hfx_libheric_set_atom_ids => accelerator_context_set_atom_ids, &
                                 hfx_libheric_set_set_ids => accelerator_context_set_set_ids, &
                                 hfx_libheric_set_shell_ids => accelerator_context_set_shell_ids, &
                                 hfx_libheric_set_B_offset => accelerator_context_set_B_offset, &
                                 hfx_libheric_set_D_offset => accelerator_context_set_D_offset, &
                                 hfx_libheric_set_Q_offset => accelerator_context_set_Q_offset, &
                                 hfx_libheric_set_exponent_ids => accelerator_context_set_exponent_ids, &
                                 hfx_libheric_submit_peri => accelerator_context_submit_peri, &
                                 hfx_libheric_finish_quartet_class => accelerator_context_finish_quartet_class, &
                                 hfx_libheric_get_next_staged_atom_quartet => &
                                 accelerator_context_get_next_staged_atom_quartet, &
                                 hfx_libheric_prefetch_cached_atom_quartet => &
                                 accelerator_context_prefetch_cached_atom_quartet, &
                                 hfx_libheric_update_positions => accelerator_context_update_positions, &
                                 hfx_libheric_update_cell => accelerator_context_update_cell, &
                                 LIBHERIC_MAX_AM
   USE ISO_C_BINDING, ONLY: C_BOOL, &
                            hfx_libheric_accelerator_context => C_PTR
#endif
   USE particle_types, ONLY: particle_type
   USE kinds, ONLY: dp, &
                    int_1, &
                    int_8, &
                    default_string_length

#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: hfx_libheric_accelerator_context, &
             hfx_libheric_atom_quartet, &
             hfx_libheric_acc_kind, &
             hfx_libheric_acc_device, &
             hfx_libheric_initialize, &
             hfx_libheric_release, &
             hfx_libheric_query_accelerator_devices, &
             hfx_libheric_create_accelerator_contexts, &
             hfx_libheric_free_accelerator_contexts, &
             hfx_libheric_is_functional, &
             hfx_libheric_set_potential_operator, &
             hfx_libheric_set_quartet_class, &
             hfx_libheric_set_atom_ids, &
             hfx_libheric_set_set_ids, &
             hfx_libheric_set_shell_ids, &
             hfx_libheric_set_B_offset, &
             hfx_libheric_set_D_offset, &
             hfx_libheric_set_Q_offset, &
             hfx_libheric_set_exponent_ids, &
             hfx_libheric_submit_peri, &
             hfx_libheric_finish_quartet_class, &
             hfx_libheric_get_next_staged_atom_quartet, &
             hfx_libheric_prefetch_cached_atom_quartet, &
             hfx_libheric_update_positions, &
             hfx_libheric_update_cell

#if !defined(__LIBHERIC)

   TYPE hfx_libheric_accelerator_context
      LOGICAL :: functional = .FALSE.
   END TYPE hfx_libheric_accelerator_context

   TYPE hfx_libheric_acc_kind
      CHARACTER(LEN=default_string_length) :: name = ""
      CHARACTER(LEN=default_string_length) :: type = ""
      CHARACTER(LEN=default_string_length) :: library = ""
   END TYPE hfx_libheric_acc_kind

   TYPE hfx_libheric_acc_device
      CHARACTER(LEN=default_string_length) :: name = ""
      CHARACTER(LEN=default_string_length) :: bdf = ""
      CHARACTER(LEN=default_string_length) :: cpu_name = ""
      INTEGER                              :: num_cores = 0
      TYPE(hfx_libheric_acc_kind)          :: kind = hfx_libheric_acc_kind()
   END TYPE hfx_libheric_acc_device

   TYPE hfx_libheric_atom_quartet
      INTEGER                                  :: quartet_id(4) = 0
      REAL(dp), DIMENSION(:, :), POINTER       :: integrals => NULL()
      INTEGER(int_1), DIMENSION(:, :), POINTER :: shellset_ids => NULL()
   END TYPE hfx_libheric_atom_quartet

#endif
CONTAINS

! **************************************************************************************************
!> \brief packs atom centers and CP2K's basis sets into compact arrays to initialize libheric
!> \param max_set maximum number of sets in any basis_parameter_l
!> \param nkind number of atom kinds
!> \param l_max maximum angular momentum to consider
!> \param basis_parameter_l libheric basis sets (one per angular momentum and atom kind)
!> \param cell_mat hmat of the simulation cell
!> \param acc_dev selected accelerator device description
!> \param particle_set list of atom centers and kinds
!> \param mem_available memory libheric may use, in bytes
!> \param eps_schwarz Schwarz screening threshold
!> \param eps_storage_scaling factor turning eps_schwarz into the threshold for screening the integral storage
!> \param compute_raw_cartesian if true, libheric stores raw (unnormalized and uncontracted)
!>        cartesian integrals instead of contracted spherical ones
!> \param ctx_handles libheric accelerator contexts (one per core of acc_dev)
! **************************************************************************************************
   SUBROUTINE hfx_libheric_create_accelerator_contexts(max_set, nkind, l_max, basis_parameter_l, &
                                                       cell_mat, acc_dev, particle_set, &
                                                       mem_available, eps_schwarz, eps_storage_scaling, &
                                                       compute_raw_cartesian, ctx_handles)
      INTEGER, INTENT(IN)                                :: max_set, nkind, l_max
      TYPE(hfx_libheric_basis_type), &
         DIMENSION(nkind, 0:l_max), TARGET, INTENT(IN) :: basis_parameter_l
      REAL(dp), DIMENSION(3, 3), INTENT(IN)              :: cell_mat
      TYPE(hfx_libheric_acc_device), INTENT(IN)          :: acc_dev
      TYPE(particle_type), DIMENSION(:), INTENT(IN)      :: particle_set
      INTEGER(int_8), INTENT(IN)                         :: mem_available
      REAL(dp), INTENT(IN)                               :: eps_schwarz, eps_storage_scaling
      LOGICAL, INTENT(IN)                                :: compute_raw_cartesian
      TYPE(hfx_libheric_accelerator_context), &
         DIMENSION(:), ALLOCATABLE, INTENT(OUT)        :: ctx_handles
#if defined(__LIBHERIC)
      INTEGER                                  :: i, ikind, iset, &
                                                  ishell, l, coeff_ctr, n_coeff, &
                                                  iexp, exp_ctr, n_exp, natom
      LOGICAL(C_BOOL)                                    :: internal_compute_raw_cartesian
      INTEGER, DIMENSION(:), ALLOCATABLE                 :: atom_kinds
      INTEGER, DIMENSION(:, :), ALLOCATABLE              :: kind_nset
      INTEGER, DIMENSION(:, :, :), ALLOCATABLE           :: set_nexp, set_nshl
      REAL(dp), DIMENSION(:, :), ALLOCATABLE             :: atom_positions
      REAL(dp), DIMENSION(:), ALLOCATABLE                :: exponents, coefficients

      CPASSERT(l_max <= LIBHERIC_MAX_AM)
      natom = SIZE(particle_set)
      ALLOCATE (atom_positions(3, natom))
      ALLOCATE (atom_kinds(natom))
      DO i = 1, natom
         atom_positions(:, i) = particle_set(i)%r(:)
         atom_kinds(i) = particle_set(i)%atomic_kind%kind_number - 1 ! Make 0-indexed
         CPASSERT(particle_set(i)%atom_index == i)
      END DO

      ALLOCATE (kind_nset(nkind, 0:l_max))
      n_exp = 0
      n_coeff = 0
      DO l = 0, l_max
         DO ikind = 1, nkind
            ASSOCIATE (bp => basis_parameter_l(ikind, l))
               kind_nset(ikind, l) = bp%nset
               DO iset = 1, bp%nset
                  n_exp = n_exp + bp%npgf(iset)
                  n_coeff = n_coeff + bp%nshell(iset)*bp%npgf(iset)
               END DO
            END ASSOCIATE
         END DO
      END DO

      ALLOCATE (exponents(n_exp))
      ALLOCATE (coefficients(n_coeff))
      ALLOCATE (set_nexp(max_set, nkind, 0:l_max))
      ALLOCATE (set_nshl(max_set, nkind, 0:l_max))

      exp_ctr = 0
      coeff_ctr = 0
      DO l = 0, l_max
         DO ikind = 1, nkind
            ASSOCIATE (bp => basis_parameter_l(ikind, l))
            DO iset = 1, bp%nset
               set_nexp(iset, ikind, l) = bp%npgf(iset)
               set_nshl(iset, ikind, l) = bp%nshell(iset)
               DO iexp = 1, bp%npgf(iset)
                  exp_ctr = exp_ctr + 1
                  exponents(exp_ctr) = bp%zet(iexp, iset)
               END DO
               DO ishell = 1, bp%nshell(iset)
                  DO iexp = 1, bp%npgf(iset)
                     coeff_ctr = coeff_ctr + 1
                     coefficients(coeff_ctr) = bp%gcc(iexp, ishell, iset)
                  END DO
               END DO
            END DO
            END ASSOCIATE
         END DO
      END DO

      ALLOCATE (ctx_handles(acc_dev%num_cores))
      internal_compute_raw_cartesian = LOGICAL(compute_raw_cartesian, KIND=C_BOOL)
      CALL hfx_libheric_allocate_accelerator_contexts(ctx_handles(1), acc_dev, SIZE(ctx_handles), &
                                                      mem_available, &
                                                      eps_schwarz, &
                                                      eps_storage_scaling, &
                                                      internal_compute_raw_cartesian, &
                                                      cell_mat, atom_positions, atom_kinds, &
                                                      exponents, coefficients, &
                                                      kind_nset, set_nexp, set_nshl)
#else
      CPABORT("CP2K was compiled without libheric support.")
      MARK_USED(max_set)
      MARK_USED(nkind)
      MARK_USED(l_max)
      MARK_USED(basis_parameter_l)
      MARK_USED(cell_mat)
      MARK_USED(acc_dev)
      MARK_USED(particle_set)
      MARK_USED(mem_available)
      MARK_USED(eps_schwarz)
      MARK_USED(eps_storage_scaling)
      MARK_USED(compute_raw_cartesian)
      MARK_USED(ctx_handles)
#endif
   END SUBROUTINE hfx_libheric_create_accelerator_contexts

#if !defined(__LIBHERIC)

! **************************************************************************************************
!> \brief ...
!> \param mpi_rank ...
!> \return ...
! **************************************************************************************************
   LOGICAL FUNCTION hfx_libheric_initialize(mpi_rank) RESULT(initialized)
      INTEGER, INTENT(IN)                                :: mpi_rank

      initialized = .FALSE.
      MARK_USED(mpi_rank)
   END FUNCTION hfx_libheric_initialize

! **************************************************************************************************
!> \brief ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_release()
   END SUBROUTINE hfx_libheric_release

! **************************************************************************************************
!> \brief ...
!> \param kinds ...
!> \param devices ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_query_accelerator_devices(kinds, devices)
      TYPE(hfx_libheric_acc_kind), DIMENSION(:), &
         INTENT(IN)                                      :: kinds
      TYPE(hfx_libheric_acc_device), ALLOCATABLE, &
         DIMENSION(:), INTENT(OUT)                       :: devices

      ALLOCATE (devices(0))
      MARK_USED(kinds)
   END SUBROUTINE hfx_libheric_query_accelerator_devices

! **************************************************************************************************
!> \brief ...
!> \param ctx_handles ...
!> \param num_contexts ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_free_accelerator_contexts(ctx_handles, num_contexts)
      TYPE(hfx_libheric_accelerator_context), &
         DIMENSION(:), INTENT(INOUT)                     :: ctx_handles
      INTEGER, INTENT(IN)                                :: num_contexts

      MARK_USED(ctx_handles)
      MARK_USED(num_contexts)
   END SUBROUTINE hfx_libheric_free_accelerator_contexts

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \return ...
! **************************************************************************************************
   LOGICAL FUNCTION hfx_libheric_is_functional(ctx) RESULT(ctx_functional)
      TYPE(hfx_libheric_accelerator_context), INTENT(IN) :: ctx

      ctx_functional = .FALSE.
      MARK_USED(ctx)
   END FUNCTION hfx_libheric_is_functional

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param op_id ...
!> \param omega ...
!> \param cutoff_radius ...
!> \param scale_coulomb ...
!> \param scale_longrange ...
!> \param scale_gaussian ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_set_potential_operator(ctx, op_id, omega, cutoff_radius, scale_coulomb, &
                                                  scale_longrange, scale_gaussian)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      INTEGER, INTENT(IN)                                :: op_id
      REAL(dp), INTENT(IN)                               :: omega, cutoff_radius, scale_coulomb, &
                                                            scale_longrange, scale_gaussian

      MARK_USED(ctx)
      MARK_USED(op_id)
      MARK_USED(omega)
      MARK_USED(cutoff_radius)
      MARK_USED(scale_coulomb)
      MARK_USED(scale_longrange)
      MARK_USED(scale_gaussian)
   END SUBROUTINE hfx_libheric_set_potential_operator

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param la ...
!> \param lb ...
!> \param lc ...
!> \param ld ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_set_quartet_class(ctx, la, lb, lc, ld)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      INTEGER, INTENT(IN)                                :: la, lb, lc, ld

      CPABORT("CP2K was compiled without libheric support.")
      MARK_USED(ctx)
      MARK_USED(la)
      MARK_USED(lb)
      MARK_USED(lc)
      MARK_USED(ld)
   END SUBROUTINE hfx_libheric_set_quartet_class

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param atom_a ...
!> \param atom_b ...
!> \param atom_c ...
!> \param atom_d ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_set_atom_ids(ctx, atom_a, atom_b, atom_c, atom_d)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      INTEGER, INTENT(IN)                                :: atom_a, atom_b, atom_c, atom_d

      MARK_USED(ctx)
      MARK_USED(atom_a)
      MARK_USED(atom_b)
      MARK_USED(atom_c)
      MARK_USED(atom_d)
   END SUBROUTINE hfx_libheric_set_atom_ids

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param off_x ...
!> \param off_y ...
!> \param off_z ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_set_B_offset(ctx, off_x, off_y, off_z)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      INTEGER, INTENT(IN)                                :: off_x, off_y, off_z

      MARK_USED(ctx)
      MARK_USED(off_x)
      MARK_USED(off_y)
      MARK_USED(off_z)
   END SUBROUTINE hfx_libheric_set_B_offset

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param off_x ...
!> \param off_y ...
!> \param off_z ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_set_D_offset(ctx, off_x, off_y, off_z)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      INTEGER, INTENT(IN)                                :: off_x, off_y, off_z

      MARK_USED(ctx)
      MARK_USED(off_x)
      MARK_USED(off_y)
      MARK_USED(off_z)
   END SUBROUTINE hfx_libheric_set_D_offset

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param off_x ...
!> \param off_y ...
!> \param off_z ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_set_Q_offset(ctx, off_x, off_y, off_z)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      INTEGER, INTENT(IN)                                :: off_x, off_y, off_z

      MARK_USED(ctx)
      MARK_USED(off_x)
      MARK_USED(off_y)
      MARK_USED(off_z)
   END SUBROUTINE hfx_libheric_set_Q_offset

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param set_a ...
!> \param set_b ...
!> \param set_c ...
!> \param set_d ...
!> \param pmax ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_set_set_ids(ctx, set_a, set_b, set_c, set_d, pmax)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      INTEGER, INTENT(IN)                                :: set_a, set_b, set_c, set_d
      REAL(dp), INTENT(IN)                               :: pmax

      MARK_USED(ctx)
      MARK_USED(set_a)
      MARK_USED(set_b)
      MARK_USED(set_c)
      MARK_USED(set_d)
      MARK_USED(pmax)
   END SUBROUTINE hfx_libheric_set_set_ids

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param shl_a ...
!> \param shl_b ...
!> \param shl_c ...
!> \param shl_d ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_set_shell_ids(ctx, shl_a, shl_b, shl_c, shl_d)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      INTEGER, INTENT(IN)                                :: shl_a, shl_b, shl_c, shl_d

      MARK_USED(ctx)
      MARK_USED(shl_a)
      MARK_USED(shl_b)
      MARK_USED(shl_c)
      MARK_USED(shl_d)
   END SUBROUTINE hfx_libheric_set_shell_ids

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param exp_a ...
!> \param exp_b ...
!> \param exp_c ...
!> \param exp_d ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_set_exponent_ids(ctx, exp_a, exp_b, exp_c, exp_d)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      INTEGER, INTENT(IN)                                :: exp_a, exp_b, exp_c, exp_d

      MARK_USED(ctx)
      MARK_USED(exp_a)
      MARK_USED(exp_b)
      MARK_USED(exp_c)
      MARK_USED(exp_d)
   END SUBROUTINE hfx_libheric_set_exponent_ids

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_submit_peri(ctx)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx

      CPABORT("CP2K was compiled without libheric support.")
      MARK_USED(ctx)
   END SUBROUTINE hfx_libheric_submit_peri

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_finish_quartet_class(ctx)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx

      CPABORT("CP2K was compiled without libheric support.")
      MARK_USED(ctx)
   END SUBROUTINE hfx_libheric_finish_quartet_class

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param A ...
!> \param B ...
!> \param C ...
!> \param D ...
!> \return ...
! **************************************************************************************************
   LOGICAL FUNCTION hfx_libheric_prefetch_cached_atom_quartet(ctx, A, B, C, D) RESULT(quartet_available)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      INTEGER, INTENT(IN)                                :: A, B, C, D

      quartet_available = .FALSE.
      MARK_USED(ctx)
      MARK_USED(A)
      MARK_USED(B)
      MARK_USED(C)
      MARK_USED(D)
   END FUNCTION hfx_libheric_prefetch_cached_atom_quartet

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param atom_quartet ...
!> \return ...
! **************************************************************************************************
   LOGICAL FUNCTION hfx_libheric_get_next_staged_atom_quartet(ctx, atom_quartet) RESULT(quartet_available)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      TYPE(hfx_libheric_atom_quartet), INTENT(OUT)       :: atom_quartet

      quartet_available = .FALSE.
      MARK_USED(ctx)
      MARK_USED(atom_quartet)
   END FUNCTION hfx_libheric_get_next_staged_atom_quartet

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param raw_positions ...
!> \param num_positions ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_update_positions(ctx, raw_positions, num_positions)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      REAL(dp), DIMENSION(:, :), INTENT(IN)              :: raw_positions
      INTEGER, INTENT(IN)                                :: num_positions

      MARK_USED(ctx)
      MARK_USED(raw_positions)
      MARK_USED(num_positions)
   END SUBROUTINE hfx_libheric_update_positions

! **************************************************************************************************
!> \brief ...
!> \param ctx ...
!> \param raw_cell_mat ...
! **************************************************************************************************
   SUBROUTINE hfx_libheric_update_cell(ctx, raw_cell_mat)
      TYPE(hfx_libheric_accelerator_context), &
         INTENT(INOUT)                                   :: ctx
      REAL(dp), DIMENSION(3, 3), INTENT(IN)              :: raw_cell_mat

      MARK_USED(ctx)
      MARK_USED(raw_cell_mat)
   END SUBROUTINE hfx_libheric_update_cell

#endif
END MODULE hfx_libheric_wrapper
