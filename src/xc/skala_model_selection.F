!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Shared SKALA/GauXC section and model selection helpers
! **************************************************************************************************
MODULE skala_model_selection

   USE input_constants,                 ONLY: do_gpu_auto,&
                                              do_gpu_device,&
                                              do_gpu_host
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_get_subs_vals2,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_path_length,&
                                              default_string_length
   USE offload_api,                     ONLY: offload_get_chosen_device,&
                                              offload_get_device_count
   USE skala_env_types,                 ONLY: skala_backend_gauxc_conventional,&
                                              skala_backend_gauxc_model,&
                                              skala_backend_native,&
                                              skala_backend_needs_type,&
                                              skala_backend_none,&
                                              skala_model_info_type
   USE skala_gpw_features,              ONLY: skala_execution_target_type,&
                                              skala_gpw_state_type
   USE string_utilities,                ONLY: uppercase
   USE torch_api,                       ONLY: torch_cuda_device_count,&
                                              torch_cuda_is_available,&
                                              torch_use_cuda
   USE xc_input_constants,              ONLY: &
        skala_gapw_atom_composite_grid, skala_gapw_common_grid, skala_gapw_cp2k_default, &
        skala_gapw_density_partition_hard_minus_soft, skala_gapw_density_partition_hard_only, &
        skala_gapw_density_partition_none, skala_gapw_density_partition_soft_only, &
        skala_gapw_direct_valence, skala_gapw_paw_one_center, skala_gapw_paw_one_center_split
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: find_single_functional_subsection, &
             gauxc_model_none_selected, get_gauxc_section, get_skala_native_section, &
             model_key_is_none, require_skala_model_key, &
             resolve_skala_execution_target, resolve_skala_model_path, select_cuda_target, &
             skala_model_info_type, skala_backend_kind, skala_backend_needs_type, &
             skala_execution_target_type, describe_skala_backend, &
             describe_skala_functional_section, skala_dispersion_reference, &
             skala_env_model, skala_env_configure_model, skala_env_uses_skala_checkpoint, &
             skala_model_for_section, skala_functionals_kinetic_energy_density, &
             xc_section_uses_gauxc, xc_section_uses_native_skala_grid, &
             xc_section_uses_skala_checkpoint, xc_section_uses_skala_model, &
             skala_backend_none, skala_backend_native, skala_backend_gauxc_conventional, &
             skala_backend_gauxc_model

CONTAINS

! **************************************************************************************************
!> \brief Return the named functional subsection and, optionally, the number of explicit
!>        XC_FUNCTIONAL subsections.
!> \param xc_section ...
!> \param section_name ...
!> \param functional_section ...
!> \param n_subsections ...
! **************************************************************************************************
   SUBROUTINE find_single_functional_subsection(xc_section, section_name, functional_section, &
                                                n_subsections)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      CHARACTER(LEN=*), INTENT(IN)                       :: section_name
      TYPE(section_vals_type), POINTER                   :: functional_section
      INTEGER, INTENT(OUT), OPTIONAL                     :: n_subsections

      INTEGER                                            :: ifun
      TYPE(section_vals_type), POINTER                   :: functionals, xc_fun

      NULLIFY (functional_section)
      IF (PRESENT(n_subsections)) n_subsections = 0
      IF (.NOT. ASSOCIATED(xc_section)) RETURN

      functionals => section_vals_get_subs_vals(xc_section, "XC_FUNCTIONAL")
      IF (.NOT. ASSOCIATED(functionals)) RETURN

      ifun = 0
      DO
         ifun = ifun + 1
         xc_fun => section_vals_get_subs_vals2(functionals, i_section=ifun)
         IF (.NOT. ASSOCIATED(xc_fun)) EXIT
         IF (PRESENT(n_subsections)) n_subsections = n_subsections + 1
         IF (TRIM(xc_fun%section%name) == TRIM(section_name)) THEN
            IF (.NOT. ASSOCIATED(functional_section)) functional_section => xc_fun
         END IF
      END DO

   END SUBROUTINE find_single_functional_subsection

! **************************************************************************************************
!> \brief Whether a functional subsection is present and not switched off with
!>        its _SECTION_PARAMETERS_ keyword (e.g. "&GAUXC OFF").
!> \param section ...
!> \return ...
! **************************************************************************************************
   FUNCTION section_is_active(section) RESULT(active)
      TYPE(section_vals_type), POINTER                   :: section
      LOGICAL                                            :: active

      active = .FALSE.
      IF (.NOT. ASSOCIATED(section)) RETURN
      CALL section_vals_val_get(section, "_SECTION_PARAMETERS_", l_val=active)

   END FUNCTION section_is_active

! **************************************************************************************************
!> \brief Return the active CP2K-native SKALA functional subsection, if any.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION get_skala_native_section(xc_section) RESULT(native_section)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      TYPE(section_vals_type), POINTER                   :: native_section

      CALL find_single_functional_subsection(xc_section, "SKALA_NATIVE", native_section)
      IF (.NOT. section_is_active(native_section)) NULLIFY (native_section)

   END FUNCTION get_skala_native_section

! **************************************************************************************************
!> \brief Return the first active GAUXC functional subsection, if any.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION get_gauxc_section(xc_section) RESULT(gauxc_section)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      TYPE(section_vals_type), POINTER                   :: gauxc_section

      CALL find_single_functional_subsection(xc_section, "GAUXC", gauxc_section)
      IF (.NOT. section_is_active(gauxc_section)) NULLIFY (gauxc_section)

   END FUNCTION get_gauxc_section

! **************************************************************************************************
!> \brief Identify the active SKALA/GauXC backend and the selected model.
!>        Native always evaluates the SKALA model; a GauXC section selects either a
!>        conventional functional (MODEL NONE / MODEL == FUNCTIONAL) or a model.
!> \param xc_section ...
!> \param read_options ...
!> \return descriptor with backend kind, model identity and SKALA-key classification
! **************************************************************************************************
   FUNCTION describe_skala_backend(xc_section, read_options) RESULT(desc)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL, INTENT(IN), OPTIONAL                      :: read_options
      TYPE(skala_model_info_type)                        :: desc

      TYPE(section_vals_type), POINTER                   :: gauxc_section, native_section

      native_section => get_skala_native_section(xc_section)
      gauxc_section => get_gauxc_section(xc_section)
      CALL fill_skala_backend_descriptor(native_section, gauxc_section, desc, read_options)

   END FUNCTION describe_skala_backend

! **************************************************************************************************
!> \brief Identify the backend/model from a single XC_FUNCTIONAL subsection.
!>        Used by XC info dispatch, where only the subsection (SKALA_NATIVE or GAUXC) is
!>        available rather than the full XC section.
!> \param func_section ...
!> \param read_options ...
!> \return backend descriptor
! **************************************************************************************************
   FUNCTION describe_skala_functional_section(func_section, read_options) RESULT(desc)
      TYPE(section_vals_type), POINTER                   :: func_section
      LOGICAL, INTENT(IN), OPTIONAL                      :: read_options
      TYPE(skala_model_info_type)                        :: desc

      TYPE(section_vals_type), POINTER                   :: gauxc_section, native_section

      NULLIFY (gauxc_section, native_section)
      IF (ASSOCIATED(func_section)) THEN
         IF (section_is_active(func_section)) THEN
            SELECT CASE (TRIM(func_section%section%name))
            CASE ("SKALA_NATIVE")
               native_section => func_section
            CASE ("GAUXC")
               gauxc_section => func_section
            END SELECT
         END IF
      END IF
      CALL fill_skala_backend_descriptor(native_section, gauxc_section, desc, read_options)

   END FUNCTION describe_skala_functional_section

! **************************************************************************************************
!> \brief Resolve and cache the run's primary backend/model selection once.
!>        The XC model is fixed for the whole calculation, so this is called once during setup and
!>        subsequent readers use the accessors below instead of re-scanning the input sections.
!> \param skala_state the qs_env-owned SKALA state
!> \param xc_section the primary XC section
! **************************************************************************************************
   SUBROUTINE skala_env_configure_model(skala_state, xc_section)
      TYPE(skala_gpw_state_type), POINTER                :: skala_state
      TYPE(section_vals_type), POINTER                   :: xc_section

      CPASSERT(ASSOCIATED(skala_state))
      IF (skala_state%backend_resolved) RETURN

      skala_state%backend = describe_skala_backend(xc_section)
      skala_state%primary_xc_section => xc_section
      skala_state%backend_resolved = .TRUE.

   END SUBROUTINE skala_env_configure_model

! **************************************************************************************************
!> \brief Return the model record for the given XC section.
!>        Uses the cached primary record when the section matches it, otherwise reads the section.
!>        Keeps callers that accept arbitrary XC sections (EC, response, ADMM, ...) correct without
!>        exposing the cache layout to them.
!> \param xc_section the XC section to resolve
!> \param skala_state the qs_env-owned SKALA state (may be unassociated)
!> \return backend descriptor
! **************************************************************************************************
   FUNCTION skala_model_for_section(xc_section, skala_state) RESULT(desc)
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(skala_gpw_state_type), POINTER                :: skala_state
      TYPE(skala_model_info_type)                        :: desc

      IF (ASSOCIATED(skala_state)) THEN
         IF (skala_state%backend_resolved .AND. &
             ASSOCIATED(skala_state%primary_xc_section, xc_section)) THEN
            desc = skala_state%backend
            RETURN
         END IF
      END IF
      desc = describe_skala_backend(xc_section)

   END FUNCTION skala_model_for_section

! **************************************************************************************************
!> \brief Whether the XC_FUNCTIONAL subsection selects a model that enables CP2K's tau machinery.
!>        Handles the native and GauXC model backends without requiring callers to know the record.
!> \param xc_fun_section the XC_FUNCTIONAL section
!> \return ...
! **************************************************************************************************
   FUNCTION skala_functionals_kinetic_energy_density(xc_fun_section) RESULT(res)
      TYPE(section_vals_type), POINTER                   :: xc_fun_section
      LOGICAL                                            :: res

      TYPE(section_vals_type), POINTER                   :: gauxc_section, native_section
      TYPE(skala_backend_needs_type)                     :: needs
      TYPE(skala_model_info_type)                        :: desc

      res = .FALSE.
      IF (.NOT. ASSOCIATED(xc_fun_section)) RETURN

      gauxc_section => section_vals_get_subs_vals(xc_fun_section, "GAUXC")
      IF (ASSOCIATED(gauxc_section)) THEN
         desc = describe_skala_functional_section(gauxc_section, read_options=.FALSE.)
         needs = skala_backend_needs(desc%kind)
         res = res .OR. needs%kinetic_energy_density
      END IF
      native_section => section_vals_get_subs_vals(xc_fun_section, "SKALA_NATIVE")
      IF (ASSOCIATED(native_section)) THEN
         desc = describe_skala_functional_section(native_section, read_options=.FALSE.)
         needs = skala_backend_needs(desc%kind)
         res = res .OR. needs%kinetic_energy_density
      END IF

   END FUNCTION skala_functionals_kinetic_energy_density

! **************************************************************************************************
!> \brief Return the cached backend descriptor of the run's primary XC model.
!> \param skala_state the qs_env-owned SKALA state
!> \return backend descriptor
! **************************************************************************************************
   FUNCTION skala_env_model(skala_state) RESULT(desc)
      TYPE(skala_gpw_state_type), POINTER                :: skala_state
      TYPE(skala_model_info_type)                        :: desc

      CPASSERT(ASSOCIATED(skala_state))
      CPASSERT(skala_state%backend_resolved)
      desc = skala_state%backend

   END FUNCTION skala_env_model

! **************************************************************************************************
!> \brief Return true when the cached primary backend is native SKALA or MODEL SKALA.
!> \param skala_state the qs_env-owned SKALA state
!> \return ...
! **************************************************************************************************
   FUNCTION skala_env_uses_skala_checkpoint(skala_state) RESULT(uses_skala_checkpoint)
      TYPE(skala_gpw_state_type), POINTER                :: skala_state
      LOGICAL                                            :: uses_skala_checkpoint

      TYPE(skala_model_info_type)                        :: desc

      desc = skala_env_model(skala_state)
      uses_skala_checkpoint = desc%uses_skala_checkpoint

   END FUNCTION skala_env_uses_skala_checkpoint

! **************************************************************************************************
!> \brief Fill a descriptor from already-resolved native and GauXC subsections.
!> \param native_section ...
!> \param gauxc_section ...
!> \param desc ...
!> \param read_options ...
! **************************************************************************************************
   SUBROUTINE fill_skala_backend_descriptor(native_section, gauxc_section, desc, read_options)
      TYPE(section_vals_type), POINTER                   :: native_section, gauxc_section
      TYPE(skala_model_info_type), INTENT(OUT)           :: desc
      LOGICAL, INTENT(IN), OPTIONAL                      :: read_options

      LOGICAL                                            :: my_read_options

      desc%kind = skala_backend_none
      desc%is_model = .FALSE.
      desc%uses_skala_checkpoint = .FALSE.
      desc%model_name = ""
      desc%base_functional = ""
      desc%base_functional_explicit = .FALSE.
      desc%gpu_mode = do_gpu_auto
      desc%dispersion_reference = ""
      desc%needs = skala_backend_needs(skala_backend_none)
      my_read_options = .TRUE.
      IF (PRESENT(read_options)) my_read_options = read_options

      IF (ASSOCIATED(native_section)) THEN
         desc%kind = skala_backend_native
         desc%is_model = .TRUE.
         ! The native backend always evaluates a SKALA/OneDFT model.
         CALL section_vals_val_get(native_section, "MODEL", c_val=desc%model_name)
         CALL section_vals_val_get(native_section, "USE_GPU", i_val=desc%gpu_mode)
         IF (my_read_options) CALL read_native_model_options(native_section, desc)
      ELSE IF (ASSOCIATED(gauxc_section)) THEN
         CALL section_vals_val_get(gauxc_section, "FUNCTIONAL", c_val=desc%base_functional, &
                                   explicit=desc%base_functional_explicit)
         CALL section_vals_val_get(gauxc_section, "MODEL", c_val=desc%model_name)
         CALL section_vals_val_get(gauxc_section, "USE_GPU", i_val=desc%gpu_mode)
         desc%is_model = .NOT. model_key_is_none(desc%model_name, desc%base_functional)
         IF (desc%is_model) THEN
            desc%kind = skala_backend_gauxc_model
            ! The representation only applies to an active model, not conventional GauXC.
            IF (my_read_options) THEN
               CALL section_vals_val_get(gauxc_section, "PSEUDOPOTENTIAL_GAPW_REPRESENTATION", &
                                         i_val=desc%gapw_representation)
            END IF
         ELSE
            desc%kind = skala_backend_gauxc_conventional
         END IF
      END IF

      desc%uses_atom_composite_grid = desc%layout == skala_gapw_atom_composite_grid
      desc%uses_skala_checkpoint = descriptor_uses_skala_checkpoint(desc)
      IF (my_read_options) THEN
         CALL validate_model_options(desc)
         desc%needs = skala_backend_needs(desc%kind)
         desc%dispersion_reference = dispersion_reference_name(desc)
      END IF

   END SUBROUTINE fill_skala_backend_descriptor

! **************************************************************************************************
!> \brief Read the native-grid model evaluation options from the SKALA_NATIVE section.
!> \param section the SKALA_NATIVE subsection
!> \param desc backend descriptor (options filled in place)
! **************************************************************************************************
   SUBROUTINE read_native_model_options(section, desc)
      TYPE(section_vals_type), POINTER                   :: section
      TYPE(skala_model_info_type), INTENT(INOUT)         :: desc

      CALL section_vals_val_get(section, "PSEUDOPOTENTIAL_GAPW_REPRESENTATION", &
                                i_val=desc%gapw_representation)
      CALL section_vals_val_get(section, "MODEL_FP64", l_val=desc%model_fp64)
      CALL section_vals_val_get(section, "DIAGNOSTICS", l_val=desc%diagnostics)
      CALL section_vals_val_get(section, "ATOM_PARTITION", i_val=desc%atom_partition)
      CALL section_vals_val_get(section, "ATOM_CHUNKS", l_val=desc%atom_chunks)
      CALL section_vals_val_get(section, "ATOM_CHUNK_MAX_ROWS", i_val=desc%atom_chunk_max_rows)
      CALL section_vals_val_get(section, "LAYOUT", i_val=desc%layout)
      CALL section_vals_val_get(section, "GAPW_DENSITY_PARTITION", i_val=desc%gapw_density_partition)
      CALL section_vals_val_get(section, "GAPW_COMPOSITE_REFERENCE", l_val=desc%gapw_composite_reference)
      CALL section_vals_val_get(section, "GAPW_COMPOSITE_DIRECT_AO", l_val=desc%gapw_composite_direct_ao)
      CALL section_vals_val_get(section, "GAPW_ATOM_COMPOSITE_REFERENCE", &
                                l_val=desc%gapw_atom_composite_reference)
      CALL section_vals_val_get(section, "GAPW_ATOM_COMPOSITE_DIAGNOSTIC", &
                                l_val=desc%gapw_atom_composite_diagnostic)
      CALL section_vals_val_get(section, "GAPW_ATOM_COMPOSITE_COMPONENTS", &
                                i_val=desc%gapw_atom_composite_components)
      CALL section_vals_val_get(section, "GAPW_ATOM_COMPOSITE_FD_STEP", &
                                r_val=desc%gapw_atom_composite_fd_step)

   END SUBROUTINE read_native_model_options

! **************************************************************************************************
!> \brief Validate the enum-like model evaluation options read into the descriptor.
!> \param desc backend descriptor
! **************************************************************************************************
   SUBROUTINE validate_model_options(desc)
      TYPE(skala_model_info_type), INTENT(IN)            :: desc

      SELECT CASE (desc%gapw_representation)
      CASE (skala_gapw_direct_valence, skala_gapw_paw_one_center, &
            skala_gapw_cp2k_default, skala_gapw_paw_one_center_split)
         CONTINUE
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, "Unknown pseudopotential GAPW representation.")
      END SELECT
      IF (desc%kind /= skala_backend_native) RETURN

      IF (desc%atom_chunk_max_rows < -1) THEN
         CALL cp_abort(__LOCATION__, "SKALA_NATIVE%ATOM_CHUNK_MAX_ROWS must be -1, zero, or positive.")
      END IF
      SELECT CASE (desc%layout)
      CASE (skala_gapw_common_grid, skala_gapw_atom_composite_grid)
         CONTINUE
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, "Unknown native-grid layout.")
      END SELECT
      SELECT CASE (desc%gapw_density_partition)
      CASE (skala_gapw_density_partition_hard_minus_soft, skala_gapw_density_partition_hard_only, &
            skala_gapw_density_partition_soft_only, skala_gapw_density_partition_none)
         CONTINUE
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, "Unknown SKALA_NATIVE%GAPW_DENSITY_PARTITION value.")
      END SELECT

   END SUBROUTINE validate_model_options

! **************************************************************************************************
!> \brief Resolve the dispersion reference functional name for a backend descriptor.
!>        Native and MODEL SKALA use SKALA; a GauXC-identified FUNCTIONAL (or explicit) is used as
!>        is; an unidentified custom model is ambiguous and yields "none".
!> \param desc backend descriptor
!> \return reference functional name
! **************************************************************************************************
   FUNCTION dispersion_reference_name(desc) RESULT(ref_name)
      TYPE(skala_model_info_type), INTENT(IN)            :: desc
      CHARACTER(LEN=default_string_length)               :: ref_name

      IF (desc%kind == skala_backend_none) THEN
         ref_name = ""
      ELSE IF (desc%uses_skala_checkpoint) THEN
         ref_name = "SKALA"
      ELSE IF (desc%kind == skala_backend_gauxc_conventional .OR. desc%base_functional_explicit) THEN
         ref_name = ADJUSTL(desc%base_functional)
      ELSE
         ! A custom model's dispersion reference cannot be inferred from its name.
         ref_name = "none"
      END IF

   END FUNCTION dispersion_reference_name

! **************************************************************************************************
!> \brief Return the dispersion reference functional for the active SKALA/GauXC backend.
!>        The native backend and the literal MODEL SKALA use SKALA. A custom GauXC model
!>        (.fun path or model name) keeps the base FUNCTIONAL as its reference, since GauXC
!>        ships models such as pbe.fun that expect that functional's damping; users loading
!>        the official SKALA checkpoint by path can set REFERENCE_FUNCTIONAL SKALA explicitly.
!>        Conventional GauXC uses its actual FUNCTIONAL, including the PBE default. Only a
!>        custom model without an explicit FUNCTIONAL has an ambiguous dispersion reference.
!>        found is false when no backend is active.
!> \param xc_section ...
!> \param ref_name ...
!> \param found ...
! **************************************************************************************************
   SUBROUTINE skala_dispersion_reference(xc_section, ref_name, found)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      CHARACTER(LEN=*), INTENT(OUT)                      :: ref_name
      LOGICAL, INTENT(OUT)                               :: found

      TYPE(skala_model_info_type)                        :: desc

      desc = describe_skala_backend(xc_section)
      found = (desc%kind /= skala_backend_none)
      ref_name = desc%dispersion_reference

   END SUBROUTINE skala_dispersion_reference

! **************************************************************************************************
!> \brief Return true when a descriptor selects the SKALA checkpoint (native or literal MODEL SKALA).
!>        Custom .fun paths and model names are generic OneDFT models, not the SKALA checkpoint.
!> \param desc backend descriptor
!> \return ...
! **************************************************************************************************
   FUNCTION descriptor_uses_skala_checkpoint(desc) RESULT(is_skala)
      TYPE(skala_model_info_type), INTENT(IN)            :: desc
      LOGICAL                                            :: is_skala

      is_skala = desc%kind == skala_backend_native .OR. &
                 (desc%kind == skala_backend_gauxc_model .AND. model_key_is_skala(desc%model_name))

   END FUNCTION descriptor_uses_skala_checkpoint

! **************************************************************************************************
!> \brief Return true if a MODEL keyword value is the literal SKALA keyword.
!>        Only MODEL SKALA selects the built-in SKALA model; custom .fun paths and model
!>        names are treated as generic OneDFT models.
!> \param model_name the MODEL keyword value
!> \return ...
! **************************************************************************************************
   FUNCTION model_key_is_skala(model_name) RESULT(is_skala)
      CHARACTER(LEN=*), INTENT(IN)                       :: model_name
      LOGICAL                                            :: is_skala

      CHARACTER(LEN=default_path_length)                 :: model_key

      model_key = model_key_upper(model_name)
      is_skala = (TRIM(model_key) == "SKALA")

   END FUNCTION model_key_is_skala

! **************************************************************************************************
!> \brief Uppercase and left-adjust a MODEL/FUNCTIONAL keyword value for comparisons.
!> \param key_value raw keyword value
!> \return adjusted uppercase value
! **************************************************************************************************
   FUNCTION model_key_upper(key_value) RESULT(key)
      CHARACTER(LEN=*), INTENT(IN)                       :: key_value
      CHARACTER(LEN=default_path_length)                 :: key

      key = ADJUSTL(key_value)
      CALL uppercase(key)

   END FUNCTION model_key_upper

! **************************************************************************************************
!> \brief Return the backend kind from describe_skala_backend.
!> \param xc_section ...
!> \return skala_backend_none/native/gauxc_conventional/gauxc_model
! **************************************************************************************************
   FUNCTION skala_backend_kind(xc_section) RESULT(kind)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      INTEGER                                            :: kind

      TYPE(skala_model_info_type)                        :: desc

      desc = describe_skala_backend(xc_section, read_options=.FALSE.)
      kind = desc%kind

   END FUNCTION skala_backend_kind

! **************************************************************************************************
!> \brief Return the density/derivative needs for a backend kind.
!>        Native evaluates an MGGA-like feature model (rho, gradient, tau) and fills only the
!>        spin-typed needs in lsd runs. GauXC consumes the density matrix (rho) and always sets
!>        the scalar needs in addition to the spin-typed ones.
!> \param kind backend kind from describe_skala_backend
!> \return needs descriptor
! **************************************************************************************************
   FUNCTION skala_backend_needs(kind) RESULT(needs)
      INTEGER, INTENT(IN)                                :: kind
      TYPE(skala_backend_needs_type)                     :: needs

      SELECT CASE (kind)
      CASE (skala_backend_native)
         needs%rho = .TRUE.
         needs%drho = .TRUE.
         needs%tau = .TRUE.
         needs%scalar_always = .FALSE.
         needs%kinetic_energy_density = .TRUE.
         needs%max_deriv = 1
      CASE (skala_backend_gauxc_model)
         needs%rho = .TRUE.
         needs%scalar_always = .TRUE.
         needs%kinetic_energy_density = .TRUE.
         needs%max_deriv = 1
      CASE (skala_backend_gauxc_conventional)
         needs%rho = .TRUE.
         needs%scalar_always = .TRUE.
         needs%max_deriv = 1
      CASE DEFAULT
         ! no backend: leave everything unset
      END SELECT

   END FUNCTION skala_backend_needs

! **************************************************************************************************
!> \brief Return true if an active GAUXC or SKALA_NATIVE subsection is present.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION xc_section_uses_gauxc(xc_section) RESULT(uses_gauxc)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: uses_gauxc

      uses_gauxc = skala_backend_kind(xc_section) /= skala_backend_none

   END FUNCTION xc_section_uses_gauxc

! **************************************************************************************************
!> \brief Return true if an active SKALA_NATIVE subsection is present.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION xc_section_uses_native_skala_grid(xc_section) RESULT(uses_native_grid)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: uses_native_grid

      uses_native_grid = skala_backend_kind(xc_section) == skala_backend_native

   END FUNCTION xc_section_uses_native_skala_grid

! **************************************************************************************************
!> \brief Return true if the XC section selects the SKALA checkpoint (native or MODEL SKALA).
!>        Custom OneDFT models and conventional GauXC do not qualify.
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION xc_section_uses_skala_checkpoint(xc_section) RESULT(uses_skala_checkpoint)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: uses_skala_checkpoint

      TYPE(skala_model_info_type)                        :: desc

      desc = describe_skala_backend(xc_section, read_options=.FALSE.)
      uses_skala_checkpoint = descriptor_uses_skala_checkpoint(desc)

   END FUNCTION xc_section_uses_skala_checkpoint

! **************************************************************************************************
!> \brief Return true if the XC section requests a SKALA/OneDFT model.
!>        This is true for the native backend (always a SKALA model) and for any active
!>        GauXC MODEL (including custom .fun paths), but false for conventional GauXC
!>        (MODEL NONE or MODEL == FUNCTIONAL).
!> \param xc_section ...
!> \return ...
! **************************************************************************************************
   FUNCTION xc_section_uses_skala_model(xc_section) RESULT(uses_skala_model)
      TYPE(section_vals_type), INTENT(IN), POINTER       :: xc_section
      LOGICAL                                            :: uses_skala_model

      TYPE(skala_model_info_type)                        :: desc

      desc = describe_skala_backend(xc_section, read_options=.FALSE.)
      uses_skala_model = desc%is_model

   END FUNCTION xc_section_uses_skala_model

! **************************************************************************************************
!> \brief Return true when a model key selects NONE or the functional itself.
!> \param model_name ...
!> \param xc_name ...
!> \return ...
! **************************************************************************************************
   FUNCTION model_key_is_none(model_name, xc_name) RESULT(none_selected)
      CHARACTER(LEN=*), INTENT(IN)                       :: model_name, xc_name
      LOGICAL                                            :: none_selected

      CHARACTER(LEN=default_path_length)                 :: model_key, xc_key

      model_key = model_key_upper(model_name)
      xc_key = model_key_upper(xc_name)
      none_selected = (TRIM(model_key) == "" .OR. TRIM(model_key) == "NONE" .OR. &
                       TRIM(model_key) == TRIM(xc_key))

   END FUNCTION model_key_is_none

! **************************************************************************************************
!> \brief Abort when a SKALA MODEL key does not select a model or a TorchScript path.
!>        Shared by the model-path resolver and the native scope check so the condition and
!>        message live in one place.
!> \param model_name ...
!> \param context diagnostic prefix (e.g. SKALA or SKALA_NATIVE)
! **************************************************************************************************
   SUBROUTINE require_skala_model_key(model_name, context)
      CHARACTER(LEN=*), INTENT(IN)                       :: model_name, context

      CHARACTER(LEN=default_path_length)                 :: model_key

      model_key = model_key_upper(model_name)
      IF (LEN_TRIM(model_key) == 0 .OR. TRIM(model_key) == "NONE") THEN
         CPABORT(TRIM(context)//" requires MODEL SKALA or a TorchScript model path")
      END IF

   END SUBROUTINE require_skala_model_key

! **************************************************************************************************
!> \brief Return true when MODEL NONE (or no model distinct from FUNCTIONAL) is selected.
!> \param functional the GAUXC section
!> \return true when no distinct model is selected
! **************************************************************************************************
   FUNCTION gauxc_model_none_selected(functional)
      TYPE(section_vals_type), POINTER                   :: functional
      LOGICAL                                            :: gauxc_model_none_selected

      CHARACTER(LEN=default_path_length)                 :: model_name, xc_fun_name

      CALL section_vals_val_get(functional, "MODEL", c_val=model_name)
      CALL section_vals_val_get(functional, "FUNCTIONAL", c_val=xc_fun_name)
      gauxc_model_none_selected = model_key_is_none(model_name, xc_fun_name)

   END FUNCTION gauxc_model_none_selected

! **************************************************************************************************
!> \brief Resolve the CPU/GPU execution target once for the whole calculation.
!>        CUDA is opt-out: on a CUDA-capable backend AUTO/DEVICE select the GPU.
!>        HOST always selects the CPU. A CUDA-capable backend that cannot reach a
!>        usable GPU aborts with a hint to set USE_GPU HOST. The decision is
!>        memoized so later calls return the same target, and the Torch wrapper is
!>        configured once.
!> \param gpu_mode the USE_GPU selection
!> \param backend_has_gpu whether this backend was built with CUDA support
!> \param backend_name backend name for diagnostics
!> \param exec_target the resolved execution target
!> \param skala_state ...
! **************************************************************************************************
   SUBROUTINE resolve_skala_execution_target(gpu_mode, backend_has_gpu, backend_name, exec_target, &
                                             skala_state)
      INTEGER, INTENT(IN)                                :: gpu_mode
      LOGICAL, INTENT(IN)                                :: backend_has_gpu
      CHARACTER(LEN=*), INTENT(IN)                       :: backend_name
      TYPE(skala_execution_target_type), INTENT(OUT)     :: exec_target
      TYPE(skala_gpw_state_type), POINTER                :: skala_state

      CHARACTER(LEN=256)                                 :: msg

      exec_target%use_cuda = .FALSE.
      exec_target%device = -1

      SELECT CASE (gpu_mode)
      CASE (do_gpu_host)
         exec_target%use_cuda = .FALSE.
      CASE (do_gpu_device)
         IF (.NOT. backend_has_gpu) THEN
            msg = TRIM(backend_name)//": USE_GPU GPU requested, but this backend "// &
                  "was not built with CUDA support. Set USE_GPU HOST to run on the CPU."
            CPABORT(TRIM(msg))
         END IF
         CALL select_cuda_target(backend_name, exec_target)
      CASE (do_gpu_auto)
         IF (backend_has_gpu) THEN
            CALL select_cuda_target(backend_name, exec_target)
         END IF
      CASE DEFAULT
         CPABORT("Unknown USE_GPU execution-space value.")
      END SELECT

      IF (ASSOCIATED(skala_state)) THEN
         IF (skala_state%execution_resolved) THEN
            IF (skala_state%execution_target%use_cuda .NEQV. exec_target%use_cuda) THEN
               msg = "Conflicting CPU/GPU execution targets across backends. "// &
                     "All backends must agree; set USE_GPU HOST consistently."
               CPABORT(TRIM(msg))
            END IF
            exec_target = skala_state%execution_target
            RETURN
         END IF
         skala_state%execution_target = exec_target
         skala_state%execution_resolved = .TRUE.
      END IF
      CALL torch_use_cuda(exec_target%use_cuda)
   END SUBROUTINE resolve_skala_execution_target

! **************************************************************************************************
!> \brief Validate that a usable CUDA device exists and record it in the target.
!> \param backend_name backend name for diagnostics
!> \param exec_target execution target to update
!> \param n_devices ...
! **************************************************************************************************
   SUBROUTINE select_cuda_target(backend_name, exec_target, n_devices)
      CHARACTER(LEN=*), INTENT(IN)                       :: backend_name
      TYPE(skala_execution_target_type), INTENT(INOUT)   :: exec_target
      INTEGER, INTENT(OUT), OPTIONAL                     :: n_devices

      CHARACTER(LEN=256)                                 :: msg
      INTEGER                                            :: device_count

      IF (.NOT. torch_cuda_is_available()) THEN
         msg = TRIM(backend_name)//": GPU execution is the default for this CUDA "// &
               "build, but no usable CUDA device was found. Set USE_GPU HOST to run on the CPU."
         CPABORT(TRIM(msg))
      END IF
      device_count = torch_cuda_device_count()
      exec_target%device_count = device_count
      IF (PRESENT(n_devices)) n_devices = device_count
      IF (device_count <= 0) THEN
         msg = TRIM(backend_name)//": GPU execution is the default for this CUDA "// &
               "build, but no usable CUDA device was found. Set USE_GPU HOST to run on the CPU."
         CPABORT(TRIM(msg))
      END IF
      IF (offload_get_device_count() <= 0) THEN
         msg = TRIM(backend_name)//": GPU execution was requested, but the offload "// &
               "library reports no usable device. Check CUDA_VISIBLE_DEVICES and the "// &
               "MPI rank-to-device mapping, or set USE_GPU HOST."
         CPABORT(TRIM(msg))
      END IF
      exec_target%device = offload_get_chosen_device()
      IF (exec_target%device < 0 .OR. exec_target%device >= device_count) THEN
         msg = TRIM(backend_name)//": GPU execution was requested, but the offload "// &
               "library did not select a device visible to Torch. Check "// &
               "CUDA_VISIBLE_DEVICES and the MPI rank-to-device mapping, or set USE_GPU HOST."
         CPABORT(TRIM(msg))
      END IF
      exec_target%use_cuda = .TRUE.
   END SUBROUTINE select_cuda_target

! **************************************************************************************************
!> \brief Resolve MODEL SKALA to the host or CUDA model path, or return a custom path unchanged.
!> \param model_name ...
!> \param use_cuda ...
!> \param model_path ...
! **************************************************************************************************
   SUBROUTINE resolve_skala_model_path(model_name, use_cuda, model_path)
      CHARACTER(LEN=*), INTENT(IN)                       :: model_name
      LOGICAL, INTENT(IN)                                :: use_cuda
      CHARACTER(LEN=*), INTENT(OUT)                      :: model_path

      CHARACTER(LEN=default_path_length)                 :: model_key
      INTEGER                                            :: env_status

      model_key = ADJUSTL(model_name)
      CALL uppercase(model_key)
      CALL require_skala_model_key(model_name, "SKALA")
      IF (TRIM(model_key) == "SKALA") THEN
         IF (use_cuda) THEN
            CALL GET_ENVIRONMENT_VARIABLE("SKALA_CUDA_MODEL", model_path, STATUS=env_status)
            IF (env_status /= 0 .OR. LEN_TRIM(model_path) == 0) THEN
               CPABORT("GPU execution of SKALA requires SKALA_CUDA_MODEL")
            END IF
         ELSE
            CALL GET_ENVIRONMENT_VARIABLE("SKALA_MODEL", model_path, STATUS=env_status)
            IF (env_status /= 0 .OR. LEN_TRIM(model_path) == 0) THEN
               CPABORT("SKALA requires the SKALA_MODEL environment variable")
            END IF
         END IF
      ELSE
         model_path = model_name
      END IF

   END SUBROUTINE resolve_skala_model_path

END MODULE skala_model_selection
