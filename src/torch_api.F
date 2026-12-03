!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
MODULE torch_api
   USE ISO_C_BINDING,                   ONLY: &
        C_ASSOCIATED, C_BOOL, C_CHAR, C_DOUBLE, C_FLOAT, C_F_POINTER, C_INT, C_INT32_T, C_INT64_T, &
        C_LOC, C_NULL_CHAR, C_NULL_PTR, C_PTR
   USE kinds,                           ONLY: default_string_length,&
                                              dp,&
                                              int_4,&
                                              int_8,&
                                              sp
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   TYPE torch_tensor_type
      PRIVATE
      TYPE(C_PTR)                          :: c_ptr = C_NULL_PTR
   END TYPE torch_tensor_type

   TYPE torch_dict_type
      PRIVATE
      TYPE(C_PTR)                          :: c_ptr = C_NULL_PTR
   END TYPE torch_dict_type

   TYPE torch_model_type
      PRIVATE
      TYPE(C_PTR)                          :: c_ptr = C_NULL_PTR
   END TYPE torch_model_type

   #:set max_dim = 3
   INTERFACE torch_tensor_from_array
      #:for ndims  in range(1, max_dim+1)
         MODULE PROCEDURE torch_tensor_from_array_int32_${ndims}$d
         MODULE PROCEDURE torch_tensor_from_array_float_${ndims}$d
         MODULE PROCEDURE torch_tensor_from_array_int64_${ndims}$d
         MODULE PROCEDURE torch_tensor_from_array_double_${ndims}$d
      #:endfor
   END INTERFACE torch_tensor_from_array

   INTERFACE torch_tensor_reset_from_array
      #:for ndims  in range(1, max_dim+1)
         MODULE PROCEDURE torch_tensor_reset_from_array_double_${ndims}$d
      #:endfor
   END INTERFACE torch_tensor_reset_from_array

   INTERFACE torch_tensor_data_ptr
      #:for ndims  in range(1, max_dim+1)
         MODULE PROCEDURE torch_tensor_data_ptr_int32_${ndims}$d
         MODULE PROCEDURE torch_tensor_data_ptr_float_${ndims}$d
         MODULE PROCEDURE torch_tensor_data_ptr_int64_${ndims}$d
         MODULE PROCEDURE torch_tensor_data_ptr_double_${ndims}$d
      #:endfor
   END INTERFACE torch_tensor_data_ptr

   INTERFACE torch_model_get_attr
      MODULE PROCEDURE torch_model_get_attr_string
      MODULE PROCEDURE torch_model_get_attr_double
      MODULE PROCEDURE torch_model_get_attr_int64
      MODULE PROCEDURE torch_model_get_attr_int32
      MODULE PROCEDURE torch_model_get_attr_strlist
   END INTERFACE torch_model_get_attr

   PUBLIC :: torch_tensor_type, torch_tensor_expand_dim, torch_tensor_from_array, &
             torch_tensor_narrow, torch_tensor_release
   PUBLIC :: torch_tensor_reset_from_array
   PUBLIC :: torch_tensor_data_ptr, torch_tensor_backward, torch_tensor_backward_scalar
   PUBLIC :: torch_tensor_grad, torch_tensor_grad_batch3, torch_tensor_hessian_vector
   PUBLIC :: torch_tensor_to_device_leaf, torch_tensor_on_current_device
   PUBLIC :: torch_tensor_item_double, torch_tensor_weighted_sum
   PUBLIC :: torch_dict_type, torch_dict_clone, torch_dict_create, torch_dict_insert
   PUBLIC :: torch_dict_get, torch_dict_release
   PUBLIC :: torch_model_type, torch_model_load, torch_model_load_with_metadata, &
             torch_model_forward, torch_model_release
   PUBLIC :: torch_model_disable_parameter_gradients, torch_model_forward_mol_tensor, &
             torch_model_remap_device_constants
   PUBLIC :: torch_tensor_autograd, torch_tensor_linear_combination, torch_tensor_multiply
   PUBLIC :: torch_tensor_cat, torch_tensor_accumulate, torch_tensor_to_host
   PUBLIC :: torch_model_prepare_higher_derivatives
   PUBLIC :: torch_model_promote_float32
   PUBLIC :: torch_model_get_attr, torch_model_read_metadata
   PUBLIC :: torch_cuda_device_count, torch_cuda_is_available
   PUBLIC :: torch_allow_tf32, torch_model_freeze, torch_model_freeze_preserving_method, &
             torch_use_cuda, torch_get_use_cuda

CONTAINS

   #:set typenames = ['int32', 'float', 'int64', 'double']
   #:set types_f = ['INTEGER(kind=int_4)', 'REAL(sp)', 'INTEGER(kind=int_8)', 'REAL(dp)']
   #:set types_c = ['INTEGER(kind=C_INT32_T)', 'REAL(kind=C_FLOAT)', 'INTEGER(kind=C_INT64_T)', 'REAL(kind=C_DOUBLE)']

   #:for ndims in range(1, max_dim+1)
      #:for typename, type_f, type_c in zip(typenames, types_f, types_c)

! **************************************************************************************************
!> \brief Creates a Torch tensor from an array. The passed array has to outlive the tensor!
!>        The source must be an ALLOCATABLE to prevent passing a temporary array.
!> \author Ole Schuett
! **************************************************************************************************
         SUBROUTINE torch_tensor_from_array_${typename}$_${ndims}$d(tensor, source, requires_grad)
            TYPE(torch_tensor_type), INTENT(INOUT)             :: tensor
            #:set arraydims = ", ".join(":" for i in range(ndims))
            ${type_f}$, DIMENSION(${arraydims}$), ALLOCATABLE, INTENT(IN)  :: source
            LOGICAL, OPTIONAL, INTENT(IN)                      :: requires_grad

#if defined(__LIBTORCH)
            INTEGER(KIND=int_8), DIMENSION(${ndims}$)          :: sizes_c
            LOGICAL                                            :: my_req_grad

            INTERFACE
               SUBROUTINE torch_c_tensor_from_array_${typename}$(tensor, req_grad, ndims, sizes, source) &
                  BIND(C, name="torch_c_tensor_from_array_${typename}$")
                  IMPORT :: C_PTR, C_INT, C_INT32_T, C_INT64_T, C_FLOAT, C_DOUBLE, C_BOOL
                  TYPE(C_PTR)                                  :: tensor
                  LOGICAL(KIND=C_BOOL), VALUE                  :: req_grad
                  INTEGER(KIND=C_INT), VALUE                   :: ndims
                  INTEGER(KIND=C_INT64_T), DIMENSION(*)        :: sizes
                  ${type_c}$, DIMENSION(*)                     :: source
               END SUBROUTINE torch_c_tensor_from_array_${typename}$
            END INTERFACE

            my_req_grad = .FALSE.
            IF (PRESENT(requires_grad)) my_req_grad = requires_grad

            #:for axis in range(ndims)
               sizes_c(${axis + 1}$) = SIZE(source, ${ndims - axis}$) ! C arrays are stored row-major.
            #:endfor

            CPASSERT(.NOT. C_ASSOCIATED(tensor%c_ptr))
            CALL torch_c_tensor_from_array_${typename}$(tensor=tensor%c_ptr, &
                                                        req_grad=LOGICAL(my_req_grad, C_BOOL), &
                                                        ndims=${ndims}$, &
                                                        sizes=sizes_c, &
                                                        source=source)
            CPASSERT(C_ASSOCIATED(tensor%c_ptr))
#else
            CPABORT("CP2K compiled without the Torch library.")
            MARK_USED(tensor)
            MARK_USED(source)
            MARK_USED(requires_grad)
#endif
         END SUBROUTINE torch_tensor_from_array_${typename}$_${ndims}$d

! **************************************************************************************************
!> \brief Copies data from a Torch tensor to an array.
!>        The returned pointer is only valide during the tensor's lifetime!
!> \author Ole Schuett
! **************************************************************************************************
         SUBROUTINE torch_tensor_data_ptr_${typename}$_${ndims}$d(tensor, data_ptr)
            TYPE(torch_tensor_type), INTENT(IN)                :: tensor
            #:set arraydims = ", ".join(":" for i in range(ndims))
            ${type_f}$, DIMENSION(${arraydims}$), POINTER      :: data_ptr

#if defined(__LIBTORCH)
            INTEGER(KIND=int_8), DIMENSION(${ndims}$)          :: sizes_f, sizes_c
            TYPE(C_PTR)                                        :: data_ptr_c

            INTERFACE
               SUBROUTINE torch_c_tensor_data_ptr_${typename}$(tensor, ndims, sizes, data_ptr) &
                  BIND(C, name="torch_c_tensor_data_ptr_${typename}$")
                  IMPORT :: C_CHAR, C_PTR, C_INT, C_INT32_T, C_INT64_T
                  TYPE(C_PTR), VALUE                           :: tensor
                  INTEGER(KIND=C_INT), VALUE                   :: ndims
                  INTEGER(KIND=C_INT64_T), DIMENSION(*)        :: sizes
                  TYPE(C_PTR)                                  :: data_ptr
               END SUBROUTINE torch_c_tensor_data_ptr_${typename}$
            END INTERFACE

            sizes_c(:) = -1
            data_ptr_c = C_NULL_PTR
            CPASSERT(C_ASSOCIATED(tensor%c_ptr))
            CPASSERT(.NOT. ASSOCIATED(data_ptr))
            CALL torch_c_tensor_data_ptr_${typename}$(tensor=tensor%c_ptr, &
                                                      ndims=${ndims}$, &
                                                      sizes=sizes_c, &
                                                      data_ptr=data_ptr_c)

            #:for axis in range(ndims)
               sizes_f(${axis + 1}$) = sizes_c(${ndims - axis}$) ! C arrays are stored row-major.
            #:endfor

            IF (ALL(sizes_f /= 0)) THEN  ! Torch returns null pointer for zero-sized tensors.
               CPASSERT(C_ASSOCIATED(data_ptr_c))
               CALL C_F_POINTER(data_ptr_c, data_ptr, shape=sizes_f)
            END IF
#else
            CPABORT("CP2K compiled without the Torch library.")
            MARK_USED(tensor)
            MARK_USED(data_ptr)
#endif
         END SUBROUTINE torch_tensor_data_ptr_${typename}$_${ndims}$d

      #:endfor
   #:endfor

   #:for ndims in range(1, max_dim+1)

! **************************************************************************************************
!> \brief Reuses or creates a device leaf tensor and copies data into it.
!>        The source must be an ALLOCATABLE to prevent passing a temporary array.
! **************************************************************************************************
      SUBROUTINE torch_tensor_reset_from_array_double_${ndims}$d(tensor, source, requires_grad, &
                                                                 reallocated)
         TYPE(torch_tensor_type), INTENT(INOUT)             :: tensor
         #:set arraydims = ", ".join(":" for i in range(ndims))
         REAL(dp), DIMENSION(${arraydims}$), ALLOCATABLE, INTENT(IN)  :: source
         LOGICAL, OPTIONAL, INTENT(IN)                      :: requires_grad
         LOGICAL, OPTIONAL, INTENT(OUT)                     :: reallocated

#if defined(__LIBTORCH)
         INTEGER(KIND=int_8), DIMENSION(${ndims}$)          :: sizes_c
         LOGICAL                                            :: my_req_grad
         LOGICAL(KIND=C_BOOL)                               :: reallocated_c

         INTERFACE
            FUNCTION torch_c_tensor_reset_from_array_double_status(tensor, req_grad, ndims, sizes, source) &
               RESULT(reallocated_flag) BIND(C, name="torch_c_tensor_reset_from_array_double_status")
               IMPORT :: C_PTR, C_INT, C_INT64_T, C_DOUBLE, C_BOOL
               TYPE(C_PTR)                                  :: tensor
               LOGICAL(KIND=C_BOOL), VALUE                  :: req_grad
               INTEGER(KIND=C_INT), VALUE                   :: ndims
               INTEGER(KIND=C_INT64_T), DIMENSION(*)        :: sizes
               REAL(KIND=C_DOUBLE), DIMENSION(*)            :: source
               LOGICAL(KIND=C_BOOL)                         :: reallocated_flag
            END FUNCTION torch_c_tensor_reset_from_array_double_status
         END INTERFACE

         my_req_grad = .FALSE.
         IF (PRESENT(requires_grad)) my_req_grad = requires_grad

         #:for axis in range(ndims)
            sizes_c(${axis + 1}$) = SIZE(source, ${ndims - axis}$) ! C arrays are stored row-major.
         #:endfor

         reallocated_c = torch_c_tensor_reset_from_array_double_status( &
            tensor=tensor%c_ptr, &
            req_grad=LOGICAL(my_req_grad, C_BOOL), &
            ndims=${ndims}$, &
            sizes=sizes_c, &
            source=source)
         IF (PRESENT(reallocated)) reallocated = reallocated_c
         CPASSERT(C_ASSOCIATED(tensor%c_ptr))
#else
         CPABORT("CP2K compiled without the Torch library.")
         MARK_USED(tensor)
         MARK_USED(source)
         MARK_USED(requires_grad)
         MARK_USED(reallocated)
#endif
      END SUBROUTINE torch_tensor_reset_from_array_double_${ndims}$d

   #:endfor

! **************************************************************************************************
!> \brief Creates an expanded tensor view along one singleton dimension.
! **************************************************************************************************
   SUBROUTINE torch_tensor_expand_dim(tensor, dim, extent, RESULT)
      TYPE(torch_tensor_type), INTENT(IN)                :: tensor
      INTEGER, INTENT(IN)                                :: dim, extent
      TYPE(torch_tensor_type), INTENT(INOUT)             :: result

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_tensor_expand_dim(tensor, dim, extent, RESULT) &
            BIND(C, name="torch_c_tensor_expand_dim")
            IMPORT :: C_INT64_T, C_PTR
            TYPE(C_PTR), VALUE                           :: tensor
            INTEGER(KIND=C_INT64_T), VALUE               :: dim, extent
            TYPE(C_PTR)                                  :: result
         END SUBROUTINE torch_c_tensor_expand_dim
      END INTERFACE

      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
      CPASSERT(.NOT. C_ASSOCIATED(result%c_ptr))
      CPASSERT(dim >= 0)
      CPASSERT(extent >= 0)
      CALL torch_c_tensor_expand_dim(tensor=tensor%c_ptr, &
                                     dim=INT(dim, C_INT64_T), &
                                     extent=INT(extent, C_INT64_T), &
                                     RESULT=result%c_ptr)
      CPASSERT(C_ASSOCIATED(result%c_ptr))
#else
      CPABORT("CP2K compiled without the Torch library.")
      MARK_USED(tensor)
      MARK_USED(dim)
      MARK_USED(extent)
      MARK_USED(RESULT)
#endif
   END SUBROUTINE torch_tensor_expand_dim

! **************************************************************************************************
!> \brief Creates a view of a contiguous tensor slice.
! **************************************************************************************************
   SUBROUTINE torch_tensor_narrow(tensor, dim, start_index, length, RESULT)
      TYPE(torch_tensor_type), INTENT(IN)                :: tensor
      INTEGER, INTENT(IN)                                :: dim, start_index, length
      TYPE(torch_tensor_type), INTENT(INOUT)             :: result

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_tensor_narrow(tensor, dim, start_index, length, RESULT) &
            BIND(C, name="torch_c_tensor_narrow")
            IMPORT :: C_INT64_T, C_PTR
            TYPE(C_PTR), VALUE                           :: tensor
            INTEGER(KIND=C_INT64_T), VALUE               :: dim, start_index, length
            TYPE(C_PTR)                                  :: result
         END SUBROUTINE torch_c_tensor_narrow
      END INTERFACE

      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
      CPASSERT(.NOT. C_ASSOCIATED(result%c_ptr))
      CPASSERT(dim >= 0)
      CPASSERT(start_index >= 0)
      CPASSERT(length >= 0)
      CALL torch_c_tensor_narrow(tensor=tensor%c_ptr, &
                                 dim=INT(dim, C_INT64_T), &
                                 start_index=INT(start_index, C_INT64_T), &
                                 length=INT(length, C_INT64_T), &
                                 RESULT=result%c_ptr)
      CPASSERT(C_ASSOCIATED(result%c_ptr))
#else
      CPABORT("CP2K compiled without the Torch library.")
      MARK_USED(tensor)
      MARK_USED(dim)
      MARK_USED(start_index)
      MARK_USED(length)
      MARK_USED(RESULT)
#endif
   END SUBROUTINE torch_tensor_narrow

! **************************************************************************************************
!> \brief Runs autograd on a Torch tensor.
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE torch_tensor_backward(tensor, outer_grad)
      TYPE(torch_tensor_type), INTENT(IN)                :: tensor
      TYPE(torch_tensor_type), INTENT(IN)                :: outer_grad

#if defined(__LIBTORCH)
      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'torch_tensor_backward'
      INTEGER                                            :: handle

      INTERFACE
         SUBROUTINE torch_c_tensor_backward(tensor, outer_grad) &
            BIND(C, name="torch_c_tensor_backward")
            IMPORT :: C_CHAR, C_PTR
            TYPE(C_PTR), VALUE                           :: tensor
            TYPE(C_PTR), VALUE                           :: outer_grad
         END SUBROUTINE torch_c_tensor_backward
      END INTERFACE

      CALL timeset(routineN, handle)
      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
      CPASSERT(C_ASSOCIATED(outer_grad%c_ptr))
      CALL torch_c_tensor_backward(tensor=tensor%c_ptr, outer_grad=outer_grad%c_ptr)
      CALL timestop(handle)
#else
      CPABORT("CP2K compiled without the Torch library.")
      MARK_USED(tensor)
      MARK_USED(outer_grad)
#endif
   END SUBROUTINE torch_tensor_backward

! **************************************************************************************************
!> \brief Runs autograd on a scalar Torch tensor.
! **************************************************************************************************
   SUBROUTINE torch_tensor_backward_scalar(tensor)
      TYPE(torch_tensor_type), INTENT(IN)                :: tensor

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_tensor_backward_scalar(tensor) &
            BIND(C, name="torch_c_tensor_backward_scalar")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                           :: tensor
         END SUBROUTINE torch_c_tensor_backward_scalar
      END INTERFACE

      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
      CALL torch_c_tensor_backward_scalar(tensor=tensor%c_ptr)
#else
      CPABORT("CP2K compiled without the Torch library.")
      MARK_USED(tensor)
#endif
   END SUBROUTINE torch_tensor_backward_scalar

! **************************************************************************************************
!> \brief Apply the Hessian of a scalar tensor to independent input directions.
! **************************************************************************************************
   SUBROUTINE torch_tensor_hessian_vector(tensor, inputs, directions, responses, status, to_host)
      TYPE(torch_tensor_type), INTENT(IN)                :: tensor, inputs(:), directions(:)
      TYPE(torch_tensor_type), INTENT(INOUT)             :: responses(:)
      INTEGER, OPTIONAL, INTENT(OUT)                     :: status
      LOGICAL, OPTIONAL, INTENT(IN)                      :: to_host
#if defined(__LIBTORCH)
      TYPE(C_PTR)                                        :: input_ptrs(SIZE(inputs)), &
                                                            direction_ptrs(SIZE(inputs)), response_ptrs(SIZE(inputs))
      INTEGER                                            :: i
      INTEGER(C_INT)                                     :: c_status
      LOGICAL                                            :: host
      INTERFACE
         SUBROUTINE torch_c_tensor_hessian_vector(tensor, count, inputs, directions, responses, to_host, status) &
            BIND(C, name="torch_c_tensor_hessian_vector")
            IMPORT :: C_INT, C_PTR, C_BOOL
            TYPE(C_PTR), VALUE                           :: tensor
            INTEGER(C_INT), VALUE                        :: count
            TYPE(C_PTR), INTENT(IN)                      :: inputs(*), directions(*)
            TYPE(C_PTR), INTENT(OUT)                     :: responses(*)
            LOGICAL(C_BOOL), VALUE                       :: to_host
            INTEGER(C_INT), INTENT(OUT)                  :: status
         END SUBROUTINE torch_c_tensor_hessian_vector
      END INTERFACE
      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
      CPASSERT(SIZE(inputs) > 0)
      CPASSERT(SIZE(directions) == SIZE(inputs))
      CPASSERT(SIZE(responses) == SIZE(inputs))
      DO i = 1, SIZE(inputs)
         CPASSERT(C_ASSOCIATED(inputs(i)%c_ptr))
         CPASSERT(C_ASSOCIATED(directions(i)%c_ptr))
         CPASSERT(.NOT. C_ASSOCIATED(responses(i)%c_ptr))
         input_ptrs(i) = inputs(i)%c_ptr
         direction_ptrs(i) = directions(i)%c_ptr
      END DO
      response_ptrs = C_NULL_PTR
      host = .TRUE.
      IF (PRESENT(to_host)) host = to_host
      CALL torch_c_tensor_hessian_vector(tensor%c_ptr, INT(SIZE(inputs), C_INT), &
                                         input_ptrs, direction_ptrs, response_ptrs, LOGICAL(host, C_BOOL), c_status)
      IF (PRESENT(status)) THEN
         status = c_status
      ELSE
         CPASSERT(c_status == 0)
      END IF
      DO i = 1, SIZE(inputs)
         responses(i)%c_ptr = response_ptrs(i)
         IF (c_status == 0) THEN
            CPASSERT(C_ASSOCIATED(responses(i)%c_ptr))
         END IF
      END DO
#else
      MARK_USED(tensor)
      MARK_USED(inputs)
      MARK_USED(directions)
      MARK_USED(responses)
      MARK_USED(status)
      MARK_USED(to_host)
      CPABORT("CP2K was compiled without LibTorch support.")
#endif
   END SUBROUTINE torch_tensor_hessian_vector

! **************************************************************************************************
!> \brief Differentiate a scalar while optionally retaining its derivative graph.
! **************************************************************************************************
   SUBROUTINE torch_tensor_autograd(tensor, inputs, outputs, create_graph, status)
      TYPE(torch_tensor_type), INTENT(IN)                :: tensor, inputs(:)
      TYPE(torch_tensor_type), INTENT(INOUT)             :: outputs(:)
      LOGICAL, INTENT(IN)                                :: create_graph
      INTEGER, INTENT(OUT)                               :: status
#if defined(__LIBTORCH)
      TYPE(C_PTR)                                        :: input_ptrs(SIZE(inputs)), output_ptrs(SIZE(inputs))
      INTEGER                                            :: i
      INTEGER(C_INT)                                     :: c_status
      INTERFACE
         SUBROUTINE torch_c_tensor_autograd(tensor, count, inputs, outputs, create_graph, status) &
            BIND(C, name="torch_c_tensor_autograd")
            IMPORT :: C_BOOL, C_INT, C_PTR
            TYPE(C_PTR), VALUE                           :: tensor
            INTEGER(C_INT), VALUE                        :: count
            TYPE(C_PTR), INTENT(IN)                      :: inputs(*)
            TYPE(C_PTR), INTENT(INOUT)                   :: outputs(*)
            LOGICAL(C_BOOL), VALUE                       :: create_graph
            INTEGER(C_INT), INTENT(OUT)                  :: status
         END SUBROUTINE torch_c_tensor_autograd
      END INTERFACE
      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
      CPASSERT(SIZE(inputs) > 0 .AND. SIZE(outputs) == SIZE(inputs))
      DO i = 1, SIZE(inputs)
         CPASSERT(C_ASSOCIATED(inputs(i)%c_ptr))
         CPASSERT(.NOT. C_ASSOCIATED(outputs(i)%c_ptr))
         input_ptrs(i) = inputs(i)%c_ptr
      END DO
      output_ptrs = C_NULL_PTR
      CALL torch_c_tensor_autograd(tensor%c_ptr, INT(SIZE(inputs), C_INT), input_ptrs, output_ptrs, &
                                   LOGICAL(create_graph, C_BOOL), c_status)
      status = c_status
      DO i = 1, SIZE(inputs)
         outputs(i)%c_ptr = output_ptrs(i)
      END DO
#else
      MARK_USED(tensor)
      MARK_USED(inputs)
      MARK_USED(outputs)
      MARK_USED(create_graph)
      MARK_USED(status)
      CPABORT("CP2K was compiled without LibTorch support.")
#endif
   END SUBROUTINE torch_tensor_autograd

! **************************************************************************************************
!> \brief Form a linear combination using tensor broadcasting.
! **************************************************************************************************
   SUBROUTINE torch_tensor_linear_combination(inputs, coefficients, RESULT)
      TYPE(torch_tensor_type), INTENT(IN)                :: inputs(:)
      REAL(KIND=dp), INTENT(IN)                          :: coefficients(:)
      TYPE(torch_tensor_type), INTENT(INOUT)             :: result
#if defined(__LIBTORCH)
      TYPE(C_PTR)                                        :: input_ptrs(SIZE(inputs))
      INTEGER                                            :: i
      INTERFACE
         SUBROUTINE torch_c_tensor_linear_combination(count, inputs, coefficients, RESULT) &
            BIND(C, name="torch_c_tensor_linear_combination")
            IMPORT :: C_DOUBLE, C_INT, C_PTR
            INTEGER(C_INT), VALUE                        :: count
            TYPE(C_PTR), INTENT(IN)                      :: inputs(*)
            REAL(C_DOUBLE), INTENT(IN)                   :: coefficients(*)
            TYPE(C_PTR), INTENT(OUT)                     :: result
         END SUBROUTINE torch_c_tensor_linear_combination
      END INTERFACE
      CPASSERT(SIZE(inputs) > 0 .AND. SIZE(coefficients) == SIZE(inputs))
      CPASSERT(.NOT. C_ASSOCIATED(result%c_ptr))
      DO i = 1, SIZE(inputs)
         CPASSERT(C_ASSOCIATED(inputs(i)%c_ptr))
         input_ptrs(i) = inputs(i)%c_ptr
      END DO
      CALL torch_c_tensor_linear_combination(INT(SIZE(inputs), C_INT), input_ptrs, coefficients, result%c_ptr)
#else
      MARK_USED(inputs)
      MARK_USED(coefficients)
      MARK_USED(RESULT)
      CPABORT("CP2K was compiled without LibTorch support.")
#endif
   END SUBROUTINE torch_tensor_linear_combination

! **************************************************************************************************
!> \brief Multiply tensors with broadcasting.
! **************************************************************************************************
   SUBROUTINE torch_tensor_multiply(first, second, RESULT)
      TYPE(torch_tensor_type), INTENT(IN)                :: first, second
      TYPE(torch_tensor_type), INTENT(INOUT)             :: result
#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_tensor_multiply(first, second, RESULT) BIND(C, name="torch_c_tensor_multiply")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                           :: first, second
            TYPE(C_PTR), INTENT(OUT)                     :: result
         END SUBROUTINE torch_c_tensor_multiply
      END INTERFACE
      CPASSERT(C_ASSOCIATED(first%c_ptr) .AND. C_ASSOCIATED(second%c_ptr))
      CPASSERT(.NOT. C_ASSOCIATED(result%c_ptr))
      CALL torch_c_tensor_multiply(first%c_ptr, second%c_ptr, result%c_ptr)
#else
      MARK_USED(first)
      MARK_USED(second)
      MARK_USED(RESULT)
      CPABORT("CP2K was compiled without LibTorch support.")
#endif
   END SUBROUTINE torch_tensor_multiply

! **************************************************************************************************
!> \brief Concatenate tensors along the leading dimension.
! **************************************************************************************************
   SUBROUTINE torch_tensor_cat(inputs, RESULT)
      TYPE(torch_tensor_type), INTENT(IN)                :: inputs(:)
      TYPE(torch_tensor_type), INTENT(INOUT)             :: result
#if defined(__LIBTORCH)
      TYPE(C_PTR)                                        :: input_ptrs(SIZE(inputs))
      INTEGER                                            :: i
      INTERFACE
         SUBROUTINE torch_c_tensor_cat(count, inputs, RESULT) BIND(C, name="torch_c_tensor_cat")
            IMPORT :: C_INT, C_PTR
            INTEGER(C_INT), VALUE                        :: count
            TYPE(C_PTR), INTENT(IN)                      :: inputs(*)
            TYPE(C_PTR), INTENT(OUT)                     :: result
         END SUBROUTINE torch_c_tensor_cat
      END INTERFACE
      CPASSERT(SIZE(inputs) > 0 .AND. .NOT. C_ASSOCIATED(result%c_ptr))
      DO i = 1, SIZE(inputs)
         CPASSERT(C_ASSOCIATED(inputs(i)%c_ptr))
         input_ptrs(i) = inputs(i)%c_ptr
      END DO
      CALL torch_c_tensor_cat(INT(SIZE(inputs), C_INT), input_ptrs, result%c_ptr)
#else
      MARK_USED(inputs)
      MARK_USED(RESULT)
      CPABORT("CP2K was compiled without LibTorch support.")
#endif
   END SUBROUTINE torch_tensor_cat

! **************************************************************************************************
!> \brief Accumulate a detached, weighted tensor on its current device.
! **************************************************************************************************
   SUBROUTINE torch_tensor_accumulate(sum, term, weight)
      TYPE(torch_tensor_type), INTENT(INOUT)             :: sum
      TYPE(torch_tensor_type), INTENT(IN)                :: term
      REAL(KIND=dp), INTENT(IN)                          :: weight
#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_tensor_accumulate(sum, term, weight) BIND(C, name="torch_c_tensor_accumulate")
            IMPORT :: C_DOUBLE, C_PTR
            TYPE(C_PTR), INTENT(INOUT)                   :: sum
            TYPE(C_PTR), VALUE                           :: term
            REAL(C_DOUBLE), VALUE                        :: weight
         END SUBROUTINE torch_c_tensor_accumulate
      END INTERFACE
      CPASSERT(C_ASSOCIATED(term%c_ptr))
      CALL torch_c_tensor_accumulate(sum%c_ptr, term%c_ptr, weight)
#else
      MARK_USED(sum)
      MARK_USED(term)
      MARK_USED(weight)
      CPABORT("CP2K was compiled without LibTorch support.")
#endif
   END SUBROUTINE torch_tensor_accumulate

! **************************************************************************************************
!> \brief Check a tensor and copy it to contiguous host memory.
! **************************************************************************************************
   SUBROUTINE torch_tensor_to_host(tensor, status)
      TYPE(torch_tensor_type), INTENT(INOUT)             :: tensor
      INTEGER, INTENT(OUT)                               :: status
#if defined(__LIBTORCH)
      INTEGER(C_INT)                                     :: c_status
      INTERFACE
         SUBROUTINE torch_c_tensor_to_host(tensor, status) BIND(C, name="torch_c_tensor_to_host")
            IMPORT :: C_INT, C_PTR
            TYPE(C_PTR), INTENT(INOUT)                   :: tensor
            INTEGER(C_INT), INTENT(OUT)                  :: status
         END SUBROUTINE torch_c_tensor_to_host
      END INTERFACE
      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
      CALL torch_c_tensor_to_host(tensor%c_ptr, c_status)
      status = c_status
#else
      MARK_USED(tensor)
      MARK_USED(status)
      CPABORT("CP2K was compiled without LibTorch support.")
#endif
   END SUBROUTINE torch_tensor_to_host

! **************************************************************************************************
!> \brief Moves a tensor to the active Torch device and makes it an autograd leaf.
! **************************************************************************************************
   SUBROUTINE torch_tensor_to_device_leaf(tensor, requires_grad)
      TYPE(torch_tensor_type), INTENT(INOUT)             :: tensor
      LOGICAL, INTENT(IN)                                :: requires_grad

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_tensor_to_device_leaf(tensor, req_grad) &
            BIND(C, name="torch_c_tensor_to_device_leaf")
            IMPORT :: C_BOOL, C_PTR
            TYPE(C_PTR)                                  :: tensor
            LOGICAL(KIND=C_BOOL), VALUE                  :: req_grad
         END SUBROUTINE torch_c_tensor_to_device_leaf
      END INTERFACE

      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
      CALL torch_c_tensor_to_device_leaf(tensor=tensor%c_ptr, &
                                         req_grad=LOGICAL(requires_grad, C_BOOL))
      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
#else
      CPABORT("CP2K compiled without the Torch library.")
      MARK_USED(tensor)
      MARK_USED(requires_grad)
#endif
   END SUBROUTINE torch_tensor_to_device_leaf

! **************************************************************************************************
!> \brief Check whether a tensor resides on the active Torch device.
! **************************************************************************************************
   FUNCTION torch_tensor_on_current_device(tensor) RESULT(matches)
      TYPE(torch_tensor_type), INTENT(IN)                :: tensor
      LOGICAL                                            :: matches

#if defined(__LIBTORCH)
      INTERFACE
         FUNCTION torch_c_tensor_on_current_device(tensor) BIND(C, name="torch_c_tensor_on_current_device") &
            RESULT(on_device)
            IMPORT :: C_BOOL, C_PTR
            TYPE(C_PTR), VALUE                           :: tensor
            LOGICAL(KIND=C_BOOL)                         :: on_device
         END FUNCTION torch_c_tensor_on_current_device
      END INTERFACE

      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
      matches = torch_c_tensor_on_current_device(tensor%c_ptr)
#else
      matches = .FALSE.
      MARK_USED(tensor)
      CPABORT("CP2K compiled without the Torch library.")
#endif
   END FUNCTION torch_tensor_on_current_device

! **************************************************************************************************
!> \brief Select whether Torch wrappers should use CUDA when available.
! **************************************************************************************************
   SUBROUTINE torch_use_cuda(use_cuda)
      LOGICAL, INTENT(IN)                                :: use_cuda

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_use_cuda(use_cuda) BIND(C, name="torch_c_use_cuda")
            IMPORT :: C_BOOL
            LOGICAL(KIND=C_BOOL), VALUE                  :: use_cuda
         END SUBROUTINE torch_c_use_cuda
      END INTERFACE

      CALL torch_c_use_cuda(use_cuda=LOGICAL(use_cuda, C_BOOL))
#else
      MARK_USED(use_cuda)
#endif
   END SUBROUTINE torch_use_cuda

! **************************************************************************************************
!> \brief Return whether Torch wrappers currently select CUDA when available.
! **************************************************************************************************
   FUNCTION torch_get_use_cuda() RESULT(use_cuda)
      LOGICAL                                            :: use_cuda

#if defined(__LIBTORCH)
      INTERFACE
         FUNCTION torch_c_get_use_cuda() BIND(C, name="torch_c_get_use_cuda")
            IMPORT :: C_BOOL
            LOGICAL(KIND=C_BOOL)                         :: torch_c_get_use_cuda
         END FUNCTION torch_c_get_use_cuda
      END INTERFACE

      use_cuda = torch_c_get_use_cuda()
#else
      use_cuda = .FALSE.
#endif
   END FUNCTION torch_get_use_cuda

! **************************************************************************************************
!> \brief Returns the gradient of a Torch tensor which was computed by autograd.
!> \param allow_unused Return zeros for an unused differentiable input. Default is false.
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE torch_tensor_grad(tensor, grad, allow_unused)
      TYPE(torch_tensor_type), INTENT(IN)                :: tensor
      TYPE(torch_tensor_type), INTENT(INOUT)             :: grad
      LOGICAL, OPTIONAL, INTENT(IN)                      :: allow_unused

#if defined(__LIBTORCH)
      LOGICAL                                            :: unused

      INTERFACE
         SUBROUTINE torch_c_tensor_grad(tensor, grad, allow_unused) &
            BIND(C, name="torch_c_tensor_grad")
            IMPORT :: C_PTR, C_BOOL
            TYPE(C_PTR), VALUE                           :: tensor
            TYPE(C_PTR)                                  :: grad
            LOGICAL(KIND=C_BOOL), VALUE                  :: allow_unused
         END SUBROUTINE torch_c_tensor_grad
      END INTERFACE

      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
      CPASSERT(.NOT. C_ASSOCIATED(grad%c_ptr))
      unused = .FALSE.
      IF (PRESENT(allow_unused)) unused = allow_unused
      CALL torch_c_tensor_grad(tensor=tensor%c_ptr, grad=grad%c_ptr, allow_unused=LOGICAL(unused, C_BOOL))
      CPASSERT(C_ASSOCIATED(grad%c_ptr))
#else
      CPABORT("CP2K compiled without the Torch library.")
      MARK_USED(tensor)
      MARK_USED(grad)
      MARK_USED(allow_unused)
#endif
   END SUBROUTINE torch_tensor_grad

! **************************************************************************************************
!> \brief Copies three autograd gradients to CPU memory.
! **************************************************************************************************
   SUBROUTINE torch_tensor_grad_batch3(tensor1, tensor2, tensor3, grad1, grad2, grad3)
      TYPE(torch_tensor_type), INTENT(IN)                :: tensor1, tensor2, tensor3
      TYPE(torch_tensor_type), INTENT(INOUT)             :: grad1, grad2, grad3

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_tensor_grad_batch3(tensor1, tensor2, tensor3, grad1, grad2, grad3) &
            BIND(C, name="torch_c_tensor_grad_batch3")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                           :: tensor1, tensor2, tensor3
            TYPE(C_PTR)                                  :: grad1, grad2, grad3
         END SUBROUTINE torch_c_tensor_grad_batch3
      END INTERFACE

      CPASSERT(C_ASSOCIATED(tensor1%c_ptr))
      CPASSERT(C_ASSOCIATED(tensor2%c_ptr))
      CPASSERT(C_ASSOCIATED(tensor3%c_ptr))
      CPASSERT(.NOT. C_ASSOCIATED(grad1%c_ptr))
      CPASSERT(.NOT. C_ASSOCIATED(grad2%c_ptr))
      CPASSERT(.NOT. C_ASSOCIATED(grad3%c_ptr))
      CALL torch_c_tensor_grad_batch3(tensor1=tensor1%c_ptr, tensor2=tensor2%c_ptr, &
                                      tensor3=tensor3%c_ptr, grad1=grad1%c_ptr, &
                                      grad2=grad2%c_ptr, grad3=grad3%c_ptr)
      CPASSERT(C_ASSOCIATED(grad1%c_ptr))
      CPASSERT(C_ASSOCIATED(grad2%c_ptr))
      CPASSERT(C_ASSOCIATED(grad3%c_ptr))
#else
      CPABORT("CP2K compiled without the Torch library.")
      MARK_USED(tensor1)
      MARK_USED(tensor2)
      MARK_USED(tensor3)
      MARK_USED(grad1)
      MARK_USED(grad2)
      MARK_USED(grad3)
#endif
   END SUBROUTINE torch_tensor_grad_batch3

! **************************************************************************************************
!> \brief Returns the weighted sum of two Torch tensors.
! **************************************************************************************************
   SUBROUTINE torch_tensor_weighted_sum(values, weights, RESULT)
      TYPE(torch_tensor_type), INTENT(IN)                :: values, weights
      TYPE(torch_tensor_type), INTENT(INOUT)             :: result

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_tensor_weighted_sum(values, weights, RESULT) &
            BIND(C, name="torch_c_tensor_weighted_sum")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                           :: values
            TYPE(C_PTR), VALUE                           :: weights
            TYPE(C_PTR)                                  :: result
         END SUBROUTINE torch_c_tensor_weighted_sum
      END INTERFACE

      CPASSERT(C_ASSOCIATED(values%c_ptr))
      CPASSERT(C_ASSOCIATED(weights%c_ptr))
      CPASSERT(.NOT. C_ASSOCIATED(result%c_ptr))
      CALL torch_c_tensor_weighted_sum(values=values%c_ptr, weights=weights%c_ptr, RESULT=result%c_ptr)
      CPASSERT(C_ASSOCIATED(result%c_ptr))
#else
      CPABORT("CP2K compiled without the Torch library.")
      MARK_USED(values)
      MARK_USED(weights)
      MARK_USED(RESULT)
#endif
   END SUBROUTINE torch_tensor_weighted_sum

! **************************************************************************************************
!> \brief Returns a scalar double value from a Torch tensor.
! **************************************************************************************************
   FUNCTION torch_tensor_item_double(tensor) RESULT(value)
      TYPE(torch_tensor_type), INTENT(IN)                :: tensor
      REAL(KIND=dp)                                      :: value

#if defined(__LIBTORCH)
      INTERFACE
         FUNCTION torch_c_tensor_item_double(tensor) RESULT(value) &
            BIND(C, name="torch_c_tensor_item_double")
            IMPORT :: C_DOUBLE, C_PTR
            TYPE(C_PTR), VALUE                           :: tensor
            REAL(KIND=C_DOUBLE)                          :: value
         END FUNCTION torch_c_tensor_item_double
      END INTERFACE

      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
      value = torch_c_tensor_item_double(tensor=tensor%c_ptr)
#else
      value = 0.0_dp
      CPABORT("CP2K compiled without the Torch library.")
      MARK_USED(tensor)
#endif
   END FUNCTION torch_tensor_item_double

! **************************************************************************************************
!> \brief Releases a Torch tensor and all its ressources.
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE torch_tensor_release(tensor)
      TYPE(torch_tensor_type), INTENT(INOUT)               :: tensor

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_tensor_release(tensor) BIND(C, name="torch_c_tensor_release")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                        :: tensor
         END SUBROUTINE torch_c_tensor_release
      END INTERFACE

      CALL torch_c_tensor_release(tensor=tensor%c_ptr)
      tensor%c_ptr = C_NULL_PTR
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(tensor)
#endif
   END SUBROUTINE torch_tensor_release

! **************************************************************************************************
!> \brief Creates an empty Torch dictionary.
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE torch_dict_create(dict)
      TYPE(torch_dict_type), INTENT(INOUT)               :: dict

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_dict_create(dict) BIND(C, name="torch_c_dict_create")
            IMPORT :: C_PTR
            TYPE(C_PTR)                               :: dict
         END SUBROUTINE torch_c_dict_create
      END INTERFACE

      CPASSERT(.NOT. C_ASSOCIATED(dict%c_ptr))
      CALL torch_c_dict_create(dict=dict%c_ptr)
      CPASSERT(C_ASSOCIATED(dict%c_ptr))
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(dict)
#endif
   END SUBROUTINE torch_dict_create

! **************************************************************************************************
!> \brief Clones a Torch dictionary.
! **************************************************************************************************
   SUBROUTINE torch_dict_clone(source, TARGET)
      TYPE(torch_dict_type), INTENT(IN)                  :: source
      TYPE(torch_dict_type), INTENT(INOUT)               :: target

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_dict_clone(source, TARGET) BIND(C, name="torch_c_dict_clone")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                        :: source
            TYPE(C_PTR)                               :: target
         END SUBROUTINE torch_c_dict_clone
      END INTERFACE

      CPASSERT(C_ASSOCIATED(source%c_ptr))
      CPASSERT(.NOT. C_ASSOCIATED(target%c_ptr))
      CALL torch_c_dict_clone(source=source%c_ptr, TARGET=target%c_ptr)
      CPASSERT(C_ASSOCIATED(target%c_ptr))
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(source)
      MARK_USED(TARGET)
#endif
   END SUBROUTINE torch_dict_clone

! **************************************************************************************************
!> \brief Inserts a Torch tensor into a Torch dictionary.
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE torch_dict_insert(dict, key, tensor)
      TYPE(torch_dict_type), INTENT(INOUT)               :: dict
      CHARACTER(LEN=*), INTENT(IN)                       :: key
      TYPE(torch_tensor_type), INTENT(IN)                :: tensor

#if defined(__LIBTORCH)

      INTERFACE
         SUBROUTINE torch_c_dict_insert(dict, key, tensor) &
            BIND(C, name="torch_c_dict_insert")
            IMPORT :: C_CHAR, C_PTR
            TYPE(C_PTR), VALUE                           :: dict
            CHARACTER(KIND=C_CHAR), DIMENSION(*)         :: key
            TYPE(C_PTR), VALUE                           :: tensor
         END SUBROUTINE torch_c_dict_insert
      END INTERFACE

      CPASSERT(C_ASSOCIATED(dict%c_ptr))
      CPASSERT(C_ASSOCIATED(tensor%c_ptr))
      CALL torch_c_dict_insert(dict=dict%c_ptr, key=TRIM(key)//C_NULL_CHAR, tensor=tensor%c_ptr)
#else
      CPABORT("CP2K compiled without the Torch library.")
      MARK_USED(dict)
      MARK_USED(key)
      MARK_USED(tensor)
#endif
   END SUBROUTINE torch_dict_insert

! **************************************************************************************************
!> \brief Retrieves a Torch tensor from a Torch dictionary.
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE torch_dict_get(dict, key, tensor, to_host)
      TYPE(torch_dict_type), INTENT(IN)                  :: dict
      CHARACTER(LEN=*), INTENT(IN)                       :: key
      TYPE(torch_tensor_type), INTENT(INOUT)             :: tensor
      LOGICAL, OPTIONAL, INTENT(IN)                      :: to_host

#if defined(__LIBTORCH)
      LOGICAL                                            :: host

      INTERFACE
         SUBROUTINE torch_c_dict_get(dict, key, tensor, to_host) &
            BIND(C, name="torch_c_dict_get")
            IMPORT :: C_CHAR, C_PTR, C_BOOL
            TYPE(C_PTR), VALUE                           :: dict
            CHARACTER(KIND=C_CHAR), DIMENSION(*)         :: key
            TYPE(C_PTR)                                  :: tensor
            LOGICAL(C_BOOL), VALUE                       :: to_host
         END SUBROUTINE torch_c_dict_get
      END INTERFACE

      CPASSERT(C_ASSOCIATED(dict%c_ptr))
      CPASSERT(.NOT. C_ASSOCIATED(tensor%c_ptr))
      host = .TRUE.
      IF (PRESENT(to_host)) host = to_host
      CALL torch_c_dict_get(dict=dict%c_ptr, key=TRIM(key)//C_NULL_CHAR, tensor=tensor%c_ptr, to_host=LOGICAL(host, C_BOOL))
      CPASSERT(C_ASSOCIATED(tensor%c_ptr))

#else
      CPABORT("CP2K compiled without the Torch library.")
      MARK_USED(dict)
      MARK_USED(key)
      MARK_USED(tensor)
      MARK_USED(to_host)
#endif
   END SUBROUTINE torch_dict_get

! **************************************************************************************************
!> \brief Releases a Torch dictionary and all its ressources.
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE torch_dict_release(dict)
      TYPE(torch_dict_type), INTENT(INOUT)               :: dict

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_dict_release(dict) BIND(C, name="torch_c_dict_release")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                        :: dict
         END SUBROUTINE torch_c_dict_release
      END INTERFACE

      CALL torch_c_dict_release(dict=dict%c_ptr)
      dict%c_ptr = C_NULL_PTR
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(dict)
#endif
   END SUBROUTINE torch_dict_release

! **************************************************************************************************
!> \brief Loads a Torch model from given "*.pth" file. (In Torch lingo models are called modules)
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE torch_model_load(model, filename)
      TYPE(torch_model_type), INTENT(INOUT)              :: model
      CHARACTER(LEN=*), INTENT(IN)                       :: filename

#if defined(__LIBTORCH)
      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'torch_model_load'
      INTEGER                                            :: handle

      INTERFACE
         SUBROUTINE torch_c_model_load(model, filename) BIND(C, name="torch_c_model_load")
            IMPORT :: C_PTR, C_CHAR
            TYPE(C_PTR)                               :: model
            CHARACTER(KIND=C_CHAR), DIMENSION(*)      :: filename
         END SUBROUTINE torch_c_model_load
      END INTERFACE

      CALL timeset(routineN, handle)
      CPASSERT(.NOT. C_ASSOCIATED(model%c_ptr))
      CALL torch_c_model_load(model=model%c_ptr, filename=TRIM(filename)//C_NULL_CHAR)
      CPASSERT(C_ASSOCIATED(model%c_ptr))
      CALL timestop(handle)
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(model)
      MARK_USED(filename)
#endif
   END SUBROUTINE torch_model_load

! **************************************************************************************************
!> \brief Loads a Torch model and reads two metadata entries in the same archive pass.
! **************************************************************************************************
   SUBROUTINE torch_model_load_with_metadata(model, filename, key1, value1, key2, value2)
      TYPE(torch_model_type), INTENT(INOUT)              :: model
      CHARACTER(LEN=*), INTENT(IN)                       :: filename, key1, key2
      CHARACTER(:), ALLOCATABLE, INTENT(OUT)             :: value1, value2

#if defined(__LIBTORCH)
      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'torch_model_load_with_metadata'
      INTEGER                                            :: handle, length1, length2
      TYPE(C_PTR)                                        :: content1_c, content2_c

      INTERFACE
         SUBROUTINE torch_c_model_load_with_metadata(model, filename, key1, key2, &
                                                     content1, length1, content2, length2) &
            BIND(C, name="torch_c_model_load_with_metadata")
            IMPORT :: C_CHAR, C_INT, C_PTR
            TYPE(C_PTR)                                  :: model
            CHARACTER(KIND=C_CHAR), DIMENSION(*)         :: filename, key1, key2
            TYPE(C_PTR)                                  :: content1, content2
            INTEGER(KIND=C_INT)                          :: length1, length2
         END SUBROUTINE torch_c_model_load_with_metadata
      END INTERFACE

      CALL timeset(routineN, handle)
      CPASSERT(.NOT. C_ASSOCIATED(model%c_ptr))
      content1_c = C_NULL_PTR
      content2_c = C_NULL_PTR
      length1 = -1
      length2 = -1
      CALL torch_c_model_load_with_metadata(model=model%c_ptr, &
                                            filename=TRIM(filename)//C_NULL_CHAR, &
                                            key1=TRIM(key1)//C_NULL_CHAR, &
                                            key2=TRIM(key2)//C_NULL_CHAR, &
                                            content1=content1_c, length1=length1, &
                                            content2=content2_c, length2=length2)
      CPASSERT(C_ASSOCIATED(model%c_ptr))
      CALL c_string_to_allocatable(content1_c, length1, value1)
      CALL c_string_to_allocatable(content2_c, length2, value2)
      CALL timestop(handle)
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(model)
      MARK_USED(filename)
      MARK_USED(key1)
      MARK_USED(value1)
      MARK_USED(key2)
      MARK_USED(value2)
#endif
   END SUBROUTINE torch_model_load_with_metadata

! **************************************************************************************************
!> \brief Maps serialized TorchScript device constants to the active Torch device.
! **************************************************************************************************
   SUBROUTINE torch_model_remap_device_constants(model)
      TYPE(torch_model_type), INTENT(INOUT)              :: model

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_model_remap_device_constants(model) &
            BIND(C, name="torch_c_model_remap_device_constants")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                           :: model
         END SUBROUTINE torch_c_model_remap_device_constants
      END INTERFACE

      CPASSERT(C_ASSOCIATED(model%c_ptr))
      CALL torch_c_model_remap_device_constants(model=model%c_ptr)
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(model)
#endif
   END SUBROUTINE torch_model_remap_device_constants

! **************************************************************************************************
!> \brief Promote float32 model state and explicit floating-point casts to double precision.
! **************************************************************************************************
   SUBROUTINE torch_model_promote_float32(model)
      TYPE(torch_model_type), INTENT(INOUT)              :: model

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_model_promote_float32(model) BIND(C, name="torch_c_model_promote_float32")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                           :: model
         END SUBROUTINE torch_c_model_promote_float32
      END INTERFACE

      CPASSERT(C_ASSOCIATED(model%c_ptr))
      CALL torch_c_model_promote_float32(model%c_ptr)
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(model)
#endif
   END SUBROUTINE torch_model_promote_float32

! **************************************************************************************************
!> \brief Disable gradients for inference-only model parameters.
! **************************************************************************************************
   SUBROUTINE torch_model_disable_parameter_gradients(model)
      TYPE(torch_model_type), INTENT(INOUT)              :: model

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_model_disable_parameter_gradients(model) &
            BIND(C, name="torch_c_model_disable_parameter_gradients")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                           :: model
         END SUBROUTINE torch_c_model_disable_parameter_gradients
      END INTERFACE

      CPASSERT(C_ASSOCIATED(model%c_ptr))
      CALL torch_c_model_disable_parameter_gradients(model=model%c_ptr)
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(model)
#endif
   END SUBROUTINE torch_model_disable_parameter_gradients

! **************************************************************************************************
!> \brief Prepare a loaded, unexecuted model for higher input derivatives.
! **************************************************************************************************
   SUBROUTINE torch_model_prepare_higher_derivatives(model)
      TYPE(torch_model_type), INTENT(INOUT)              :: model

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_model_prepare_higher_derivatives(model) &
            BIND(C, name="torch_c_model_prepare_higher_derivatives")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                           :: model
         END SUBROUTINE torch_c_model_prepare_higher_derivatives
      END INTERFACE

      CPASSERT(C_ASSOCIATED(model%c_ptr))
      CALL torch_c_model_prepare_higher_derivatives(model=model%c_ptr)
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(model)
#endif
   END SUBROUTINE torch_model_prepare_higher_derivatives

! **************************************************************************************************
!> \brief Evaluates the given Torch model.
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE torch_model_forward(model, inputs, outputs)
      TYPE(torch_model_type), INTENT(INOUT)              :: model
      TYPE(torch_dict_type), INTENT(IN)                  :: inputs
      TYPE(torch_dict_type), INTENT(INOUT)               :: outputs

#if defined(__LIBTORCH)
      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'torch_model_forward'
      INTEGER                                            :: handle

      INTERFACE
         SUBROUTINE torch_c_model_forward(model, inputs, outputs) BIND(C, name="torch_c_model_forward")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                        :: model
            TYPE(C_PTR), VALUE                        :: inputs
            TYPE(C_PTR), VALUE                        :: outputs
         END SUBROUTINE torch_c_model_forward
      END INTERFACE

      CALL timeset(routineN, handle)
      CPASSERT(C_ASSOCIATED(model%c_ptr))
      CPASSERT(C_ASSOCIATED(inputs%c_ptr))
      CPASSERT(C_ASSOCIATED(outputs%c_ptr))
      CALL torch_c_model_forward(model=model%c_ptr, inputs=inputs%c_ptr, outputs=outputs%c_ptr)
      CALL timestop(handle)
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(model)
      MARK_USED(inputs)
      MARK_USED(outputs)
#endif
   END SUBROUTINE torch_model_forward

! **************************************************************************************************
!> \brief Evaluates a TorchScript model method expecting keyword argument "mol".
! **************************************************************************************************
   SUBROUTINE torch_model_forward_mol_tensor(model, method_name, inputs, output, status)
      TYPE(torch_model_type), INTENT(INOUT)              :: model
      CHARACTER(LEN=*), INTENT(IN)                       :: method_name
      TYPE(torch_dict_type), INTENT(IN)                  :: inputs
      TYPE(torch_tensor_type), INTENT(INOUT)             :: output
      INTEGER, OPTIONAL, INTENT(OUT)                     :: status

#if defined(__LIBTORCH)
      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'torch_model_forward_mol_tensor'
      INTEGER                                            :: handle
      INTEGER(C_INT)                                     :: c_status

      INTERFACE
         SUBROUTINE torch_c_model_forward_mol_tensor(model, method_name, inputs, output, status) &
            BIND(C, name="torch_c_model_forward_mol_tensor")
            IMPORT :: C_CHAR, C_PTR, C_INT
            TYPE(C_PTR), VALUE                           :: model
            CHARACTER(KIND=C_CHAR), DIMENSION(*)         :: method_name
            TYPE(C_PTR), VALUE                           :: inputs
            TYPE(C_PTR)                                  :: output
            INTEGER(C_INT), INTENT(OUT)                  :: status
         END SUBROUTINE torch_c_model_forward_mol_tensor
      END INTERFACE

      CALL timeset(routineN, handle)
      CPASSERT(C_ASSOCIATED(model%c_ptr))
      CPASSERT(C_ASSOCIATED(inputs%c_ptr))
      CPASSERT(.NOT. C_ASSOCIATED(output%c_ptr))
      CALL torch_c_model_forward_mol_tensor(model=model%c_ptr, &
                                            method_name=TRIM(method_name)//C_NULL_CHAR, &
                                            inputs=inputs%c_ptr, &
                                            output=output%c_ptr, status=c_status)
      IF (PRESENT(status)) THEN
         status = c_status
      ELSE
         CPASSERT(c_status == 0)
      END IF
      IF (c_status == 0) THEN
         CPASSERT(C_ASSOCIATED(output%c_ptr))
      END IF
      CALL timestop(handle)
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(model)
      MARK_USED(method_name)
      MARK_USED(inputs)
      MARK_USED(output)
      MARK_USED(status)
#endif
   END SUBROUTINE torch_model_forward_mol_tensor

! **************************************************************************************************
!> \brief Releases a Torch model and all its ressources.
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE torch_model_release(model)
      TYPE(torch_model_type), INTENT(INOUT)              :: model

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_model_release(model) BIND(C, name="torch_c_model_release")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                        :: model
         END SUBROUTINE torch_c_model_release
      END INTERFACE

      CPASSERT(C_ASSOCIATED(model%c_ptr))
      CALL torch_c_model_release(model=model%c_ptr)
      model%c_ptr = C_NULL_PTR
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(model)
#endif
   END SUBROUTINE torch_model_release

! **************************************************************************************************
!> \brief Reads metadata entry from given "*.pth" file. (In Torch lingo they are called extra files)
!> \author Ole Schuett
! **************************************************************************************************
   FUNCTION torch_model_read_metadata(filename, key) RESULT(res)
      CHARACTER(LEN=*), INTENT(IN)                       :: filename, key
      CHARACTER(:), ALLOCATABLE                           :: res

#if defined(__LIBTORCH)
      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'torch_model_read_metadata'
      INTEGER                                            :: handle

      INTEGER                                            :: length
      TYPE(C_PTR)                                        :: content_c

      INTERFACE
         SUBROUTINE torch_c_model_read_metadata(filename, key, content, length) &
            BIND(C, name="torch_c_model_read_metadata")
            IMPORT :: C_CHAR, C_PTR, C_INT
            CHARACTER(KIND=C_CHAR), DIMENSION(*)      :: filename, key
            TYPE(C_PTR)                               :: content
            INTEGER(KIND=C_INT)                       :: length
         END SUBROUTINE torch_c_model_read_metadata
      END INTERFACE

      CALL timeset(routineN, handle)
      content_c = C_NULL_PTR
      length = -1
      CALL torch_c_model_read_metadata(filename=TRIM(filename)//C_NULL_CHAR, &
                                       key=TRIM(key)//C_NULL_CHAR, &
                                       content=content_c, &
                                       length=length)
      CALL c_string_to_allocatable(content_c, length, res)
      CALL timestop(handle)
#else
      res = ""
      MARK_USED(filename)
      MARK_USED(key)
      CPABORT("CP2K was compiled without Torch library.")
#endif
   END FUNCTION torch_model_read_metadata

! **************************************************************************************************
!> \brief Move a C-allocated null-terminated string into an allocatable Fortran string.
! **************************************************************************************************
   SUBROUTINE c_string_to_allocatable(content_c, length, res)
      TYPE(C_PTR), INTENT(INOUT)                         :: content_c
      INTEGER, INTENT(IN)                                :: length
      CHARACTER(:), ALLOCATABLE, INTENT(OUT)             :: res

#if defined(__LIBTORCH)
      CHARACTER(LEN=1, KIND=C_CHAR), DIMENSION(:), &
         POINTER                                         :: content_f
      INTEGER                                            :: i

      INTERFACE
         SUBROUTINE torch_c_free_string(content) BIND(C, name="torch_c_free_string")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                        :: content
         END SUBROUTINE torch_c_free_string
      END INTERFACE

      CPASSERT(C_ASSOCIATED(content_c))
      CPASSERT(length >= 0)

      CALL C_F_POINTER(content_c, content_f, shape=[length + 1])
      CPASSERT(content_f(length + 1) == C_NULL_CHAR)

      ALLOCATE (CHARACTER(LEN=length) :: res)
      DO i = 1, length
         CPASSERT(content_f(i) /= C_NULL_CHAR)
         res(i:i) = content_f(i)
      END DO

      NULLIFY (content_f)
      CALL torch_c_free_string(content_c)
      content_c = C_NULL_PTR

#else
      res = ""
      MARK_USED(content_c)
      MARK_USED(length)
      CPABORT("CP2K was compiled without Torch library.")
#endif
   END SUBROUTINE c_string_to_allocatable

! **************************************************************************************************
!> \brief Returns true iff the Torch CUDA backend is available.
!> \author Ole Schuett
! **************************************************************************************************
   FUNCTION torch_cuda_is_available() RESULT(res)
      LOGICAL                                            :: res

#if defined(__LIBTORCH)
      INTERFACE
         FUNCTION torch_c_cuda_is_available() BIND(C, name="torch_c_cuda_is_available")
            IMPORT :: C_BOOL
            LOGICAL(C_BOOL)                           :: torch_c_cuda_is_available
         END FUNCTION torch_c_cuda_is_available
      END INTERFACE

      res = torch_c_cuda_is_available()
#else
      CPABORT("CP2K was compiled without Torch library.")
      res = .FALSE.
#endif
   END FUNCTION torch_cuda_is_available

! **************************************************************************************************
!> \brief Return the number of CUDA devices visible to Torch.
! **************************************************************************************************
   FUNCTION torch_cuda_device_count() RESULT(count)
      INTEGER                                            :: count

#if defined(__LIBTORCH)
      INTERFACE
         FUNCTION torch_c_cuda_device_count() BIND(C, name="torch_c_cuda_device_count")
            IMPORT :: C_INT
            INTEGER(C_INT)                            :: torch_c_cuda_device_count
         END FUNCTION torch_c_cuda_device_count
      END INTERFACE

      count = torch_c_cuda_device_count()
#else
      CPABORT("CP2K was compiled without Torch library.")
      count = 0
#endif
   END FUNCTION torch_cuda_device_count

! **************************************************************************************************
!> \brief Set whether to allow the use of TF32.
!>        Needed due to changes in defaults from pytorch 1.7 to 1.11 to >=1.12
!>        See https://pytorch.org/docs/stable/notes/cuda.html
!> \author Gabriele Tocci
! **************************************************************************************************
   SUBROUTINE torch_allow_tf32(allow_tf32)
      LOGICAL, INTENT(IN)                                  :: allow_tf32

#if defined(__LIBTORCH)
      INTERFACE
         SUBROUTINE torch_c_allow_tf32(allow_tf32) BIND(C, name="torch_c_allow_tf32")
            IMPORT :: C_BOOL
            LOGICAL(C_BOOL), VALUE                  :: allow_tf32
         END SUBROUTINE torch_c_allow_tf32
      END INTERFACE

      CALL torch_c_allow_tf32(allow_tf32=LOGICAL(allow_tf32, C_BOOL))
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(allow_tf32)
#endif
   END SUBROUTINE torch_allow_tf32

! **************************************************************************************************
!> \brief Freeze the given Torch model: applies generic optimization that speed up model.
!>        See https://pytorch.org/docs/stable/generated/torch.jit.freeze.html
!> \author Gabriele Tocci
! **************************************************************************************************
   SUBROUTINE torch_model_freeze(model)
      TYPE(torch_model_type), INTENT(INOUT)              :: model

#if defined(__LIBTORCH)
      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'torch_model_freeze'
      INTEGER                                            :: handle

      INTERFACE
         SUBROUTINE torch_c_model_freeze(model) BIND(C, name="torch_c_model_freeze")
            IMPORT :: C_PTR
            TYPE(C_PTR), VALUE                        :: model
         END SUBROUTINE torch_c_model_freeze
      END INTERFACE

      CALL timeset(routineN, handle)
      CPASSERT(C_ASSOCIATED(model%c_ptr))
      CALL torch_c_model_freeze(model=model%c_ptr)
      CALL timestop(handle)
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(model)
#endif
   END SUBROUTINE torch_model_freeze

! **************************************************************************************************
!> \brief Freeze a Torch model while preserving one exported method.
!> \param model ...
!> \param method_name ...
! **************************************************************************************************
   SUBROUTINE torch_model_freeze_preserving_method(model, method_name)
      TYPE(torch_model_type), INTENT(INOUT)              :: model
      CHARACTER(LEN=*), INTENT(IN)                       :: method_name

#if defined(__LIBTORCH)
      CHARACTER(LEN=*), PARAMETER                        :: routineN = &
                                                            'torch_model_freeze_preserving_method'
      INTEGER                                            :: handle

      INTERFACE
         SUBROUTINE torch_c_model_freeze_preserving_method(model, method_name) &
            BIND(C, name="torch_c_model_freeze_preserving_method")
            IMPORT :: C_CHAR, C_PTR
            TYPE(C_PTR), VALUE                        :: model
            CHARACTER(KIND=C_CHAR), DIMENSION(*)      :: method_name
         END SUBROUTINE torch_c_model_freeze_preserving_method
      END INTERFACE

      CALL timeset(routineN, handle)
      CPASSERT(C_ASSOCIATED(model%c_ptr))
      CALL torch_c_model_freeze_preserving_method( &
         model=model%c_ptr, method_name=TRIM(method_name)//C_NULL_CHAR)
      CALL timestop(handle)
#else
      CPABORT("CP2K was compiled without Torch library.")
      MARK_USED(method_name)
      MARK_USED(model)
#endif
   END SUBROUTINE torch_model_freeze_preserving_method

   #:set typenames = ['int64', 'double', 'string']
   #:set types_f = ['INTEGER(kind=int_8)', 'REAL(dp)', 'CHARACTER(LEN=default_string_length)']
   #:set types_c = ['INTEGER(kind=C_INT64_T)', 'REAL(kind=C_DOUBLE)', 'CHARACTER(kind=C_CHAR), DIMENSION(*)']
   #:set zeros_f = ['0', '0.0_dp', '""']

   #:for typename, type_f, type_c, zero_f in zip(typenames, types_f, types_c, zeros_f)
! **************************************************************************************************
!> \brief Retrieves an attribute from a Torch model. Must be called before torch_model_freeze.
!> \author Ole Schuett
! **************************************************************************************************
      SUBROUTINE torch_model_get_attr_${typename}$(model, key, dest)
         TYPE(torch_model_type), INTENT(IN)                 :: model
         CHARACTER(LEN=*), INTENT(IN)                       :: key
         ${type_f}$, INTENT(OUT)                            :: dest

#if defined(__LIBTORCH)

         INTERFACE
            SUBROUTINE torch_c_model_get_attr_${typename}$(model, key, dest) &
               BIND(C, name="torch_c_model_get_attr_${typename}$")
               IMPORT :: C_PTR, C_CHAR, C_INT64_T, C_DOUBLE
               TYPE(C_PTR), VALUE                           :: model
               CHARACTER(KIND=C_CHAR), DIMENSION(*)         :: key
               ${type_c}$                                   :: dest
            END SUBROUTINE torch_c_model_get_attr_${typename}$
         END INTERFACE

         CALL torch_c_model_get_attr_${typename}$(model=model%c_ptr, &
                                                  key=TRIM(key)//C_NULL_CHAR, &
                                                  dest=dest)
#else
         dest = ${zero_f}$
         MARK_USED(model)
         MARK_USED(key)
         CPABORT("CP2K compiled without the Torch library.")
#endif
      END SUBROUTINE torch_model_get_attr_${typename}$
   #:endfor

! **************************************************************************************************
!> \brief Retrieves an attribute from a Torch model. Must be called before torch_model_freeze.
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE torch_model_get_attr_int32(model, key, dest)
      TYPE(torch_model_type), INTENT(IN)                 :: model
      CHARACTER(LEN=*), INTENT(IN)                       :: key
      INTEGER, INTENT(OUT)                               :: dest

      INTEGER(KIND=int_8)                                :: temp
      CALL torch_model_get_attr_int64(model, key, temp)
      CPASSERT(ABS(temp) < HUGE(dest))
      dest = INT(temp)
   END SUBROUTINE torch_model_get_attr_int32

! **************************************************************************************************
!> \brief Retrieves a list attribute from a Torch model. Must be called before torch_model_freeze.
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE torch_model_get_attr_strlist(model, key, dest)
      TYPE(torch_model_type), INTENT(IN)                 :: model
      CHARACTER(LEN=*), INTENT(IN)                       :: key
      CHARACTER(LEN=default_string_length), &
         ALLOCATABLE, DIMENSION(:)                       :: dest

#if defined(__LIBTORCH)

      INTEGER                                            :: num_items, i

      INTERFACE
         SUBROUTINE torch_c_model_get_attr_list_size(model, key, size) &
            BIND(C, name="torch_c_model_get_attr_list_size")
            IMPORT :: C_PTR, C_CHAR, C_INT
            TYPE(C_PTR), VALUE                           :: model
            CHARACTER(KIND=C_CHAR), DIMENSION(*)         :: key
            INTEGER(KIND=C_INT)                          :: size
         END SUBROUTINE torch_c_model_get_attr_list_size
      END INTERFACE

      INTERFACE
         SUBROUTINE torch_c_model_get_attr_strlist(model, key, index, dest) &
            BIND(C, name="torch_c_model_get_attr_strlist")
            IMPORT :: C_PTR, C_CHAR, C_INT
            TYPE(C_PTR), VALUE                           :: model
            CHARACTER(KIND=C_CHAR), DIMENSION(*)         :: key
            INTEGER(KIND=C_INT), VALUE                   :: index
            CHARACTER(KIND=C_CHAR), DIMENSION(*)         :: dest
         END SUBROUTINE torch_c_model_get_attr_strlist
      END INTERFACE

      CALL torch_c_model_get_attr_list_size(model=model%c_ptr, &
                                            key=TRIM(key)//C_NULL_CHAR, &
                                            size=num_items)
      ALLOCATE (dest(num_items))
      dest(:) = ""

      DO i = 1, num_items
         CALL torch_c_model_get_attr_strlist(model=model%c_ptr, &
                                             key=TRIM(key)//C_NULL_CHAR, &
                                             index=i - 1, &
                                             dest=dest(i))

      END DO
#else
      CPABORT("CP2K compiled without the Torch library.")
      MARK_USED(model)
      MARK_USED(key)
      MARK_USED(dest)
#endif

   END SUBROUTINE torch_model_get_attr_strlist

END MODULE torch_api
