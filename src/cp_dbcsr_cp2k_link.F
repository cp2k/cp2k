!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief  Routines that link DBCSR and CP2K concepts together
!> \author Ole Schuett
!> \par History
!>         01.2014 created
! **************************************************************************************************
MODULE cp_dbcsr_cp2k_link
   USE ao_util,                         ONLY: exp_radius
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE bibliography,                    ONLY: Borstnik2014,&
                                              Heinecke2016,&
                                              Schuett2016,&
                                              cite_reference
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_finalize, dbcsr_get_block_p, dbcsr_get_default_config, &
        dbcsr_has_symmetry, dbcsr_p_type, dbcsr_reserve_blocks, dbcsr_set, dbcsr_set_config, &
        dbcsr_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_allocate_matrix_set,&
                                              max_elements_per_block
   USE input_keyword_types,             ONLY: keyword_create,&
                                              keyword_release,&
                                              keyword_type
   USE input_section_types,             ONLY: section_add_keyword,&
                                              section_add_subsection,&
                                              section_create,&
                                              section_release,&
                                              section_type,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp,&
                                              int_8,&
                                              real_8
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_grid_shape,&
                                              kpoint_type
   USE orbital_pointers,                ONLY: nso
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              get_neighbor_list_set_p,&
                                              neighbor_list_iterate,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type
   USE string_utilities,                ONLY: s2a
   USE util,                            ONLY: sort
#include "./base/base_uses.f90"

   IMPLICIT NONE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'cp_dbcsr_cp2k_link'

   PUBLIC :: create_dbcsr_section
   PUBLIC :: cp_dbcsr_config
   PUBLIC :: cp_dbcsr_alloc_block_from_nbl, cp_dbcsr_create_set_from_nbl, dbcsr_nbl_pattern_type
   PUBLIC :: cp_dbcsr_to_csr_screening
   PUBLIC :: bvk_wigner_seitz_weights, scale_images_by_bvk_wigner_seitz_weight

   PRIVATE

   ! Rank-local block coordinates shared by matrices built from the same neighbor list.
   TYPE dbcsr_nbl_pattern_type
      PRIVATE
      INTEGER, ALLOCATABLE :: indices(:, :)
      INTEGER :: nblocks = 0
      LOGICAL :: symmetric = .FALSE.
   END TYPE dbcsr_nbl_pattern_type

   ! Possible drivers to use for matrix multiplications
   INTEGER, PARAMETER :: mm_driver_auto = 0
   INTEGER, PARAMETER :: mm_driver_matmul = 1
   INTEGER, PARAMETER :: mm_driver_blas = 2
   INTEGER, PARAMETER :: mm_driver_smm = 3
   INTEGER, PARAMETER :: mm_driver_xsmm = 4

   CHARACTER(LEN=*), PARAMETER :: mm_name_auto = "AUTO", &
                                  mm_name_blas = "BLAS", &
                                  mm_name_matmul = "MATMUL", &
                                  mm_name_smm = "SMM", &
                                  mm_name_xsmm = "XSMM"
CONTAINS

! **************************************************************************************************
!> \brief   Creates the dbcsr section for configuring DBCSR
!> \param section ...
!> \date    2011-04-05
!> \author  Urban Borstnik
! **************************************************************************************************
   SUBROUTINE create_dbcsr_section(section)
      TYPE(section_type), POINTER                        :: section

      INTEGER                                            :: idefault
      LOGICAL                                            :: ldefault
      REAL(KIND=dp)                                      :: rdefault
      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="DBCSR", &
                          description="Configuration options for the DBCSR library.", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE., &
                          citations=[Borstnik2014, Schuett2016])

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="mm_stack_size", &
                          description="Size of multiplication parameter stack." &
                          //" A negative value leaves the decision up to DBCSR.", &
                          usage="mm_stack_size 1000", &
                          default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="mm_driver", &
                          description="Select which backend to use preferably "// &
                          "for matrix block multiplications on the host.", &
                          usage="mm_driver blas", &
                          default_i_val=mm_driver_auto, &
                          enum_c_vals=s2a("AUTO", "BLAS", "MATMUL", "SMM", "XSMM"), &
                          enum_i_vals=[mm_driver_auto, mm_driver_blas, mm_driver_matmul, mm_driver_smm, &
                                       mm_driver_xsmm], &
                          enum_desc=s2a("Choose automatically the best available driver", &
                                        "BLAS (requires the BLAS library at link time)", &
                                        "Fortran MATMUL", &
                                        "Library optimised for Small Matrix Multiplies "// &
                                        "(requires the SMM library at link time)", &
                                        "LIBXSMM"), &
                          citations=[Heinecke2016])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(avg_elements_images=idefault)
      CALL keyword_create(keyword, __LOCATION__, name="avg_elements_images", &
                          description="Average number of elements (dense limit)" &
                          //" for each image, which also corresponds to" &
                          //" the average number of elements exchanged between MPI processes" &
                          //" during the operations." &
                          //" A negative or zero value means unlimited.", &
                          usage="avg_elements_images 10000", &
                          default_i_val=idefault)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(num_mult_images=idefault)
      CALL keyword_create(keyword, __LOCATION__, name="num_mult_images", &
                          description="Multiplicative factor for number of virtual images.", &
                          usage="num_mult_images 2", &
                          default_i_val=idefault)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(use_mpi_allocator=ldefault)
      CALL keyword_create(keyword, __LOCATION__, name="use_mpi_allocator", &
                          description="Use MPI allocator" &
                          //" to allocate buffers used in MPI communications.", &
                          usage="use_mpi_allocator T", &
                          default_l_val=ldefault)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(use_mpi_rma=ldefault)
      CALL keyword_create(keyword, __LOCATION__, name="use_mpi_rma", &
                          description="Use RMA for MPI communications" &
                          //" for each image, which also corresponds to" &
                          //" the number of elements exchanged between MPI processes" &
                          //" during the operations.", &
                          usage="use_mpi_rma F", &
                          default_l_val=ldefault)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(num_layers_3D=idefault)
      CALL keyword_create(keyword, __LOCATION__, name="num_layers_3D", &
                          description="Number of layers for the 3D multplication algorithm.", &
                          usage="num_layers_3D 1", &
                          default_i_val=idefault)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(nstacks=idefault)
      CALL keyword_create(keyword, __LOCATION__, name="n_size_mnk_stacks", &
                          description="Number of stacks to use for distinct atomic sizes" &
                          //" (e.g., 2 for a system of mostly waters). ", &
                          usage="n_size_mnk_stacks 2", &
                          default_i_val=idefault)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(use_comm_thread=ldefault)
      CALL keyword_create(keyword, __LOCATION__, name="use_comm_thread", &
                          description="During multiplication, use a thread to periodically poll" &
                          //" MPI to progress outstanding message completions.  This is" &
                          //" beneficial on systems without a DMA-capable network adapter" &
                          //" e.g. Cray XE6.", &
                          usage="use_comm_thread T", &
                          default_l_val=ldefault)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_ELEMENTS_PER_BLOCK", &
                          description="Default block size for turning dense matrices in blocked ones", &
                          usage="MAX_ELEMENTS_PER_BLOCK 32", &
                          default_i_val=max_elements_per_block)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="comm_thread_load", &
                          description="If a communications thread is used, specify how much " &
                          //"multiplication workload (%) the thread should perform in " &
                          //"addition to communication tasks. " &
                          //"A negative value leaves the decision up to DBCSR.", &
                          usage="comm_thread_load 50", &
                          default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(multrec_limit=idefault)
      CALL keyword_create(keyword, __LOCATION__, name="multrec_limit", &
                          description="Recursion limit of cache oblivious multrec algorithm.", &
                          default_i_val=idefault)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(use_mempools_cpu=ldefault)
      CALL keyword_create(keyword, __LOCATION__, name="use_mempools_cpu", &
                          description="Enable memory pools on the CPU.", &
                          default_l_val=ldefault)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (subsection)
      CALL section_create(subsection, __LOCATION__, name="TENSOR", &
                          description="Configuration options for Tensors.", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE.)

      CALL dbcsr_get_default_config(tas_split_factor=rdefault)
      CALL keyword_create(keyword, __LOCATION__, name="TAS_SPLIT_FACTOR", &
                          description="Parameter for hybrid DBCSR-TAS matrix-matrix multiplication algorithm: "// &
                          "a TAS matrix is split into s submatrices with s = N_max/(N_min*f) with f "// &
                          "given by this parameter and N_max/N_min the max/min occupancies of the matrices "// &
                          "involved in a multiplication. A large value makes the multiplication Cannon-based "// &
                          "(s=1) and a small value (> 0) makes the multiplication based on TAS algorithm "// &
                          "(s=number of MPI ranks)", &
                          default_r_val=rdefault)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      !---------------------------------------------------------------------------
      NULLIFY (subsection)
      CALL section_create(subsection, __LOCATION__, name="ACC", &
                          description="Configuration options for the ACC-Driver.", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE.)

      CALL dbcsr_get_default_config(accdrv_thread_buffers=idefault)
      CALL keyword_create(keyword, __LOCATION__, name="thread_buffers", &
                          description="Number of transfer-buffers associated with each thread and corresponding stream.", &
                          default_i_val=idefault)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(accdrv_avoid_after_busy=ldefault)
      CALL keyword_create(keyword, __LOCATION__, name="avoid_after_busy", &
                          description="If enabled, stacks are not processed by the acc-driver " &
                          //"after it has signaled congestion during a round of flushing. " &
                          //"For the next round of flusing the driver is used again.", &
                          default_l_val=ldefault)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(accdrv_min_flop_process=idefault)
      CALL keyword_create(keyword, __LOCATION__, name="min_flop_process", &
                          description="Only process stacks with more than the given number of " &
                          //"floating-point operations per stack-entry (2*m*n*k).", &
                          default_i_val=idefault)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(accdrv_stack_sort=ldefault)
      CALL keyword_create(keyword, __LOCATION__, name="stack_sort", &
                          description="Sort multiplication stacks according to C-access.", &
                          default_l_val=ldefault)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(accdrv_min_flop_sort=idefault)
      CALL keyword_create(keyword, __LOCATION__, name="min_flop_sort", &
                          description="Only sort stacks with more than the given number of " &
                          //"floating-point operations per stack-entry (2*m*n*k). " &
                          //"Alternatively, the stacks are roughly ordered through a " &
                          //"binning-scheme by Peter Messmer. (Depends on ACC%STACK_SORT)", &
                          default_i_val=idefault)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(accdrv_do_inhomogenous=ldefault)
      CALL keyword_create(keyword, __LOCATION__, name="process_inhomogenous", &
                          description="If enabled, inhomogenous stacks are also processed by the acc driver.", &
                          default_l_val=ldefault)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(accdrv_binning_nbins=idefault)
      CALL keyword_create(keyword, __LOCATION__, name="binning_nbins", &
                          description="Number of bins used when ordering " &
                          //"the stacks with the binning-scheme.", &
                          default_i_val=idefault)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL dbcsr_get_default_config(accdrv_binning_binsize=idefault)
      CALL keyword_create(keyword, __LOCATION__, name="binning_binsize", &
                          description="Size of bins used when ordering " &
                          //"the stacks with the binning-scheme.", &
                          default_i_val=idefault)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_dbcsr_section

! **************************************************************************************************
!> \brief Configures options for DBCSR
!> \param root_section ...
! **************************************************************************************************
   SUBROUTINE cp_dbcsr_config(root_section)
      TYPE(section_vals_type), POINTER                   :: root_section

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_dbcsr_config'

      INTEGER                                            :: handle, ival
      LOGICAL                                            :: lval
      REAL(KIND=real_8)                                  :: rval
      TYPE(section_vals_type), POINTER                   :: dbcsr_section

      CALL timeset(routineN, handle)

      CALL cite_reference(Borstnik2014)
      CALL cite_reference(Schuett2016)

      dbcsr_section => section_vals_get_subs_vals(root_section, "GLOBAL%DBCSR")

      CALL section_vals_val_get(dbcsr_section, "mm_stack_size", i_val=ival)
      CALL dbcsr_set_config(mm_stack_size=ival)

      CALL section_vals_val_get(dbcsr_section, "MAX_ELEMENTS_PER_BLOCK", i_val=max_elements_per_block)

      CALL section_vals_val_get(dbcsr_section, "avg_elements_images", i_val=ival)
      CALL dbcsr_set_config(avg_elements_images=ival)

      CALL section_vals_val_get(dbcsr_section, "num_mult_images", i_val=ival)
      CALL dbcsr_set_config(num_mult_images=ival)

      CALL section_vals_val_get(dbcsr_section, "n_size_mnk_stacks", i_val=ival)
      CALL dbcsr_set_config(nstacks=ival)

      CALL section_vals_val_get(dbcsr_section, "use_mpi_allocator", l_val=lval)
      CALL dbcsr_set_config(use_mpi_allocator=lval)

      CALL section_vals_val_get(dbcsr_section, "use_mpi_rma", l_val=lval)
      CALL dbcsr_set_config(use_mpi_rma=lval)

      CALL section_vals_val_get(dbcsr_section, "num_layers_3D", i_val=ival)
      CALL dbcsr_set_config(num_layers_3D=ival)

      CALL section_vals_val_get(dbcsr_section, "use_comm_thread", l_val=lval)
      CALL dbcsr_set_config(use_comm_thread=lval)

      CALL section_vals_val_get(dbcsr_section, "comm_thread_load", i_val=ival)
      CALL dbcsr_set_config(comm_thread_load=ival)

      CALL section_vals_val_get(dbcsr_section, "multrec_limit", i_val=ival)
      CALL dbcsr_set_config(multrec_limit=ival)

      CALL section_vals_val_get(dbcsr_section, "use_mempools_cpu", l_val=lval)
      CALL dbcsr_set_config(use_mempools_cpu=lval)

      CALL section_vals_val_get(dbcsr_section, "TENSOR%tas_split_factor", r_val=rval)
      CALL dbcsr_set_config(tas_split_factor=rval)

      CALL section_vals_val_get(dbcsr_section, "ACC%thread_buffers", i_val=ival)
      CALL dbcsr_set_config(accdrv_thread_buffers=ival)

      CALL section_vals_val_get(dbcsr_section, "ACC%min_flop_process", i_val=ival)
      CALL dbcsr_set_config(accdrv_min_flop_process=ival)

      CALL section_vals_val_get(dbcsr_section, "ACC%stack_sort", l_val=lval)
      CALL dbcsr_set_config(accdrv_stack_sort=lval)

      CALL section_vals_val_get(dbcsr_section, "ACC%min_flop_sort", i_val=ival)
      CALL dbcsr_set_config(accdrv_min_flop_sort=ival)

      CALL section_vals_val_get(dbcsr_section, "ACC%process_inhomogenous", l_val=lval)
      CALL dbcsr_set_config(accdrv_do_inhomogenous=lval)

      CALL section_vals_val_get(dbcsr_section, "ACC%avoid_after_busy", l_val=lval)
      CALL dbcsr_set_config(accdrv_avoid_after_busy=lval)

      CALL section_vals_val_get(dbcsr_section, "ACC%binning_nbins", i_val=ival)
      CALL dbcsr_set_config(accdrv_binning_nbins=ival)

      CALL section_vals_val_get(dbcsr_section, "ACC%binning_binsize", i_val=ival)
      CALL dbcsr_set_config(accdrv_binning_binsize=ival)

      CALL section_vals_val_get(dbcsr_section, "mm_driver", i_val=ival)
      SELECT CASE (ival)
      CASE (mm_driver_auto)
         CALL dbcsr_set_config(mm_driver="AUTO")
#if defined(__LIBXSMM)
         CALL cite_reference(Heinecke2016)
#endif
      CASE (mm_driver_blas)
         CALL dbcsr_set_config(mm_driver="BLAS")
      CASE (mm_driver_matmul)
         CALL dbcsr_set_config(mm_driver="MATMUL")
      CASE (mm_driver_smm)
         CALL dbcsr_set_config(mm_driver="SMM")
      CASE (mm_driver_xsmm)
         CALL dbcsr_set_config(mm_driver="XSMM")
         CALL cite_reference(Heinecke2016)
      CASE DEFAULT
         CPABORT("Unknown mm_driver")
      END SELECT

      CALL timestop(handle)
   END SUBROUTINE cp_dbcsr_config

! **************************************************************************************************
!> \brief allocate the blocks of a dbcsr based on the neighbor list
!> \param matrix        the matrix
!> \param sab_orb       the corresponding neighbor list
!> \param pattern       reuse only with the same unchanged sab_orb and storage symmetry.
!>                     Only the symmetry is checked.
!> \par History
!>      11.2009 created vw
!>      01.2014 moved here from cp_dbcsr_operations (Ole Schuett)
!> \author vw
!> \note
! **************************************************************************************************

   SUBROUTINE cp_dbcsr_alloc_block_from_nbl(matrix, sab_orb, pattern)
      TYPE(dbcsr_type)                                   :: matrix
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(dbcsr_nbl_pattern_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: pattern

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_dbcsr_alloc_block_from_nbl'

      INTEGER                                            :: handle, n
      TYPE(dbcsr_nbl_pattern_type), POINTER              :: blocks
      TYPE(dbcsr_nbl_pattern_type), TARGET               :: local

      CALL timeset(routineN, handle)
      CPASSERT(ASSOCIATED(sab_orb))
      CALL dbcsr_finalize(matrix)
      blocks => local
      IF (PRESENT(pattern)) blocks => pattern
      IF (.NOT. ALLOCATED(blocks%indices)) THEN
         blocks%symmetric = dbcsr_has_symmetry(matrix)
         CALL collect_nbl_blocks(sab_orb, blocks)
      ELSE
         CPASSERT(blocks%symmetric .EQV. dbcsr_has_symmetry(matrix))
      END IF

      n = blocks%nblocks
      CALL dbcsr_reserve_blocks(matrix, blocks%indices(:n, 1), blocks%indices(:n, 2))
      CALL dbcsr_finalize(matrix)
      CALL timestop(handle)

   END SUBROUTINE cp_dbcsr_alloc_block_from_nbl

! **************************************************************************************************
!> \brief Keep one block per run of images of an atom pair, in neighbor-list order.
!> \param sab_orb Local neighbor list
!> \param blocks Block coordinates in the matrix storage convention
! **************************************************************************************************
   SUBROUTINE collect_nbl_blocks(sab_orb, blocks)
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(dbcsr_nbl_pattern_type), INTENT(INOUT)        :: blocks

      INTEGER                                            :: iatom, inode, jatom, last_jatom, n
      INTEGER, ALLOCATABLE                               :: tmp(:, :)
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator

      ALLOCATE (blocks%indices(8, 2))
      n = 0
      last_jatom = 0
      CALL neighbor_list_iterator_create(nl_iterator, sab_orb)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, iatom=iatom, jatom=jatom, inode=inode)
         IF (inode > 1 .AND. jatom == last_jatom) CYCLE
         last_jatom = jatom
         IF (n == SIZE(blocks%indices, 1)) THEN
            ALLOCATE (tmp(2*n, 2))
            tmp(:n, :) = blocks%indices
            CALL MOVE_ALLOC(tmp, blocks%indices)
         END IF
         n = n + 1
         IF (blocks%symmetric) THEN
            blocks%indices(n, :) = [MIN(iatom, jatom), MAX(iatom, jatom)]
         ELSE
            blocks%indices(n, :) = [iatom, jatom]
         END IF
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)
      blocks%nblocks = n

   END SUBROUTINE collect_nbl_blocks

! **************************************************************************************************
!> \brief Create zero matrices sharing the block pattern of one neighbor list.
!> \param matrices Matrix set indexed by component and image
!> \param ncomp Number of components
!> \param nimages Number of images
!> \param template Matrix supplying the distribution and block sizes
!> \param sab_orb Neighbor list defining the local blocks
!> \param matrix_type Override the storage symmetry of the template
! **************************************************************************************************
   SUBROUTINE cp_dbcsr_create_set_from_nbl(matrices, ncomp, nimages, template, sab_orb, matrix_type)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrices
      INTEGER, INTENT(IN)                                :: ncomp, nimages
      TYPE(dbcsr_type), INTENT(IN)                       :: template
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      CHARACTER, INTENT(IN), OPTIONAL                    :: matrix_type

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_dbcsr_create_set_from_nbl'

      INTEGER                                            :: comp, handle, img
      TYPE(dbcsr_nbl_pattern_type)                       :: pattern

      CALL timeset(routineN, handle)

      CALL dbcsr_allocate_matrix_set(matrices, ncomp, nimages)
      DO img = 1, nimages
         DO comp = 1, ncomp
            ALLOCATE (matrices(comp, img)%matrix)
            CALL dbcsr_create(matrices(comp, img)%matrix, template=template, matrix_type=matrix_type)
            CALL cp_dbcsr_alloc_block_from_nbl(matrices(comp, img)%matrix, sab_orb, pattern)
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE cp_dbcsr_create_set_from_nbl

! **************************************************************************************************
!> \brief Apply distance screening to refine sparsity pattern of matrices in CSR
!>        format (using eps_pgf_orb). Currently this is used for the external
!>        library PEXSI.
!> \param ks_env ...
!> \param[in, out] csr_sparsity DBCSR matrix defining CSR sparsity pattern.
!>                              This matrix must be initialized and allocated
!>                              with exactly the same DBCSR sparsity pattern as
!>                              the DBCSR matrix that is used to create the CSR
!>                              matrix. It must have symmetric DBCSR format and
!>                              must not be filtered.
!> \par History
!>      02.2015 created [Patrick Seewald]
!> \author Patrick Seewald
! **************************************************************************************************
   SUBROUTINE cp_dbcsr_to_csr_screening(ks_env, csr_sparsity)
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(dbcsr_type), INTENT(INOUT)                    :: csr_sparsity

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_dbcsr_to_csr_screening'

      INTEGER :: atom_a, atom_b, handle, iatom, icol, ikind, ipgf, irow, iset, isgf, ishell, &
         jatom, jkind, jpgf, jset, jsgf, jshell, nkind, nset_a, nset_b
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_kind
      INTEGER, DIMENSION(:), POINTER                     :: npgf_a, npgf_b, nshell_a, nshell_b
      INTEGER, DIMENSION(:, :), POINTER                  :: l_a, l_b
      LOGICAL                                            :: do_symmetric, found
      REAL(KIND=dp)                                      :: dab, eps_pgf_orb, r_a, r_b
      REAL(KIND=dp), DIMENSION(3)                        :: rab
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: rpgfa, rpgfb, zet_a, zet_b
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: gcc_a, gcc_b
      REAL(KIND=real_8), DIMENSION(:, :), POINTER        :: screen_blk
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_list_a, basis_set_list_b
      TYPE(gto_basis_set_type), POINTER                  :: basis_set_a, basis_set_b
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: neighbour_list
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      NULLIFY (screen_blk, atomic_kind_set, basis_set_list_a, &
               basis_set_list_b, basis_set_a, basis_set_b, nl_iterator, &
               qs_kind_set, dft_control)

      CALL timeset(routineN, handle)

      CPASSERT(dbcsr_has_symmetry(csr_sparsity))

      CALL get_ks_env(ks_env, &
                      sab_orb=neighbour_list, &
                      atomic_kind_set=atomic_kind_set, &
                      qs_kind_set=qs_kind_set, &
                      dft_control=dft_control)

      eps_pgf_orb = dft_control%qs_control%eps_pgf_orb

      nkind = SIZE(qs_kind_set)
      CALL get_atomic_kind_set(atomic_kind_set, atom_of_kind=atom_of_kind)
      CPASSERT(SIZE(neighbour_list) > 0)
      CALL get_neighbor_list_set_p(neighbor_list_sets=neighbour_list, symmetric=do_symmetric)
      CPASSERT(do_symmetric)
      ALLOCATE (basis_set_list_a(nkind), basis_set_list_b(nkind))
      CALL basis_set_list_setup(basis_set_list_a, "ORB", qs_kind_set)
      CALL basis_set_list_setup(basis_set_list_b, "ORB", qs_kind_set)

      ! csr_sparsity can obtain values 0 (if zero element) or 1 (if non-zero element)
      CALL dbcsr_set(csr_sparsity, 0.0_dp)

      CALL neighbor_list_iterator_create(nl_iterator, neighbour_list)

      ! Iterate over interacting pairs of atoms corresponding to non-zero
      ! DBCSR blocks
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, &
                                ikind=ikind, jkind=jkind, &
                                iatom=iatom, jatom=jatom, &
                                r=rab)

         basis_set_a => basis_set_list_a(ikind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_a)) CYCLE
         basis_set_b => basis_set_list_b(jkind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis_set_b)) CYCLE

         atom_a = atom_of_kind(iatom)
         atom_b = atom_of_kind(jatom)

         nset_a = basis_set_a%nset
         nset_b = basis_set_b%nset
         npgf_a => basis_set_a%npgf
         npgf_b => basis_set_b%npgf
         nshell_a => basis_set_a%nshell
         nshell_b => basis_set_b%nshell

         l_a => basis_set_a%l
         l_b => basis_set_b%l
         gcc_a => basis_set_a%gcc
         gcc_b => basis_set_b%gcc
         zet_a => basis_set_a%zet
         zet_b => basis_set_b%zet

         rpgfa => basis_set_a%pgf_radius
         rpgfb => basis_set_b%pgf_radius

         IF (iatom <= jatom) THEN
            irow = iatom
            icol = jatom
         ELSE
            irow = jatom
            icol = iatom
         END IF

         CALL dbcsr_get_block_p(matrix=csr_sparsity, row=irow, col=icol, &
                                block=screen_blk, found=found)

         CPASSERT(found)

         ! Distance between atoms a and b
         dab = SQRT(rab(1)**2 + rab(2)**2 + rab(3)**2)

         ! iterate over pairs of primitive GTOs i,j, get their radii r_i, r_j according
         ! to eps_pgf_orb. Define all matrix elements as non-zero to which a
         ! contribution from two Gaussians i,j exists with r_i + r_j >= dab.

         isgf = 0
         DO iset = 1, nset_a
            DO ishell = 1, nshell_a(iset)
               jsgf = 0
               DO jset = 1, nset_b
                  DO jshell = 1, nshell_b(jset)
                     gto_loop: DO ipgf = 1, npgf_a(iset)
                        DO jpgf = 1, npgf_b(jset)
                           IF (rpgfa(ipgf, iset) + rpgfb(jpgf, jset) >= dab) THEN
                              ! more selective screening with radius calculated for each primitive GTO
                              r_a = exp_radius(l_a(ishell, iset), &
                                               zet_a(ipgf, iset), &
                                               eps_pgf_orb, &
                                               gcc_a(ipgf, ishell, iset))
                              r_b = exp_radius(l_b(jshell, jset), &
                                               zet_b(jpgf, jset), &
                                               eps_pgf_orb, &
                                               gcc_b(jpgf, jshell, jset))
                              IF (r_a + r_b >= dab) THEN
                                 IF (irow == iatom) THEN
                                    screen_blk(isgf + 1:isgf + nso(l_a(ishell, iset)), &
                                               jsgf + 1:jsgf + nso(l_b(jshell, jset))) = 1.0_dp
                                 ELSE
                                    screen_blk(jsgf + 1:jsgf + nso(l_b(jshell, jset)), &
                                               isgf + 1:isgf + nso(l_a(ishell, iset))) = 1.0_dp
                                 END IF
                                 EXIT gto_loop
                              END IF
                           END IF
                        END DO
                     END DO gto_loop
                     jsgf = jsgf + nso(l_b(jshell, jset))
                  END DO
               END DO
               isgf = isgf + nso(l_a(ishell, iset))
            END DO
         END DO
      END DO

      CALL neighbor_list_iterator_release(nl_iterator)
      DEALLOCATE (basis_set_list_a, basis_set_list_b)

      CALL timestop(handle)
   END SUBROUTINE cp_dbcsr_to_csr_screening

! **************************************************************************************************
!> \brief Compute the Wigner-Seitz weights of the neighbor-list entries in the
!>        Born-von Karman supercell of the k-point mesh. The cells R of one atom pair fall into the
!>        classes R mod N_k of the mesh N_k. A cell whose atom-pair vector is one of the m shortest
!>        of its class gets the weight 1/m, all other cells get the weight zero.
!>        A matrix X(R) = sum_k w_k X(k) exp(-ikR) repeats itself in every supercell, so on a
!>        neighbor list larger than the supercell, sum_R X(R) exp(ikR) counts each class several
!>        times. After the weighting, sum_R X(R) exp(ikR) = X(k) holds on the mesh.
!> \param sab_nl symmetric neighbor list of the matrices
!> \param kpoints k-point environment with the mesh and the image indices
!> \param weight image weights in neighbor-list order
!> \param entry_block optional (block row, block column, image) per entry
! **************************************************************************************************
   SUBROUTINE bvk_wigner_seitz_weights(sab_nl, kpoints, weight, entry_block)
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(kpoint_type), POINTER                         :: kpoints
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: weight(:)
      INTEGER, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: entry_block(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bvk_wigner_seitz_weights'
      REAL(KIND=dp), PARAMETER                           :: eps_distance = 1.0E-6_dp

      INTEGER                                            :: first, handle, iatom, ientry, jatom, &
                                                            last, natom, nentry, nshortest
      INTEGER(KIND=int_8)                                :: nclass
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:)     :: class_key
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: order
      INTEGER, DIMENSION(3)                              :: cell, cell_class, nkp_grid
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      REAL(KIND=dp)                                      :: shortest
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: distance
      REAL(KIND=dp), DIMENSION(3)                        :: rab
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator

      CALL timeset(routineN, handle)

      CALL get_kpoint_info(kpoints, cell_to_index=cell_to_index)
      nkp_grid(:) = kpoint_grid_shape(kpoints)
      CPASSERT(ALL(nkp_grid >= 1))
      nclass = INT(nkp_grid(1), int_8)*INT(nkp_grid(2), int_8)*INT(nkp_grid(3), int_8)

      ! atom pairs (iatom, jatom), image and atom-pair distance of all local list entries
      nentry = 0
      natom = 0
      CALL neighbor_list_iterator_create(nl_iterator, sab_nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, iatom=iatom, jatom=jatom)
         nentry = nentry + 1
         natom = MAX(natom, iatom, jatom)
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      IF (PRESENT(entry_block)) ALLOCATE (entry_block(3, nentry))
      ALLOCATE (distance(nentry), class_key(nentry), order(nentry), weight(nentry))
      ientry = 0
      CALL neighbor_list_iterator_create(nl_iterator, sab_nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, iatom=iatom, jatom=jatom, cell=cell, r=rab)
         ientry = ientry + 1
         ! symmetric storage: the block of the pair (iatom, jatom) has row MIN and column MAX
         IF (PRESENT(entry_block)) THEN
            entry_block(:, ientry) = [MIN(iatom, jatom), MAX(iatom, jatom), cell_to_index(cell(1), cell(2), cell(3))]
         END IF
         distance(ientry) = NORM2(rab)
         cell_class(:) = MODULO(cell(:), nkp_grid(:))
         class_key(ientry) = (INT(iatom - 1, int_8)*INT(natom, int_8) + INT(jatom - 1, int_8))*nclass + &
                             INT(cell_class(1), int_8) + INT(nkp_grid(1), int_8)* &
                             (INT(cell_class(2), int_8) + INT(nkp_grid(2), int_8)*INT(cell_class(3), int_8))
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      ! all cells of one atom pair and class are neighbors after sorting by the class key
      IF (nentry > 0) CALL sort(class_key, nentry, order)
      first = 1
      DO WHILE (first <= nentry)
         last = first
         DO WHILE (last < nentry)
            IF (class_key(last + 1) /= class_key(first)) EXIT
            last = last + 1
         END DO
         shortest = MINVAL(distance(order(first:last)))
         nshortest = COUNT(distance(order(first:last)) < shortest + eps_distance)
         DO ientry = first, last
            IF (distance(order(ientry)) < shortest + eps_distance) THEN
               weight(order(ientry)) = 1.0_dp/REAL(nshortest, dp)
            ELSE
               weight(order(ientry)) = 0.0_dp
            END IF
         END DO
         first = last + 1
      END DO

      CALL timestop(handle)

   END SUBROUTINE bvk_wigner_seitz_weights

! **************************************************************************************************
!> \brief Scale the density images before the forward transform.
!> \param matrices real-space matrices (spin, image)
!> \param sab_nl symmetric neighbor list
!> \param kpoints k-point mesh and image indices
! **************************************************************************************************
   SUBROUTINE scale_images_by_bvk_wigner_seitz_weight(matrices, sab_nl, kpoints)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrices
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(kpoint_type), POINTER                         :: kpoints

      INTEGER                                            :: ientry, img, ispin
      INTEGER, ALLOCATABLE                               :: entry_block(:, :)
      LOGICAL                                            :: found
      REAL(KIND=dp), ALLOCATABLE                         :: weight(:)
      REAL(KIND=dp), POINTER                             :: block(:, :)

      CALL bvk_wigner_seitz_weights(sab_nl, kpoints, weight, entry_block)
      DO ientry = 1, SIZE(weight)
         IF (weight(ientry) == 1.0_dp) CYCLE
         img = entry_block(3, ientry)
         DO ispin = 1, SIZE(matrices, 1)
            CALL dbcsr_get_block_p(matrices(ispin, img)%matrix, entry_block(1, ientry), &
                                   entry_block(2, ientry), block, found)
            IF (found) block(:, :) = weight(ientry)*block(:, :)
         END DO
      END DO

   END SUBROUTINE scale_images_by_bvk_wigner_seitz_weight

END MODULE cp_dbcsr_cp2k_link
