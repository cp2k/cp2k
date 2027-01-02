# Forces and stress of Hartree-Fock exchange (a/r + b erf(w r)/r) of an all-electron basis set: the first
# contraction has exponents above and below SEPARATE_CORE_VALENCE_BASIS
&GLOBAL
  PRINT_LEVEL MEDIUM
  PROJECT ${PROJECT}
  RUN_TYPE ${RUN}
&END GLOBAL

&DEBUG
  CHECK_ATOM_FORCE 1 X
  DEBUG_FORCES T
  DEBUG_STRESS_TENSOR F
  DX 0.002
  STOP_ON_MISMATCH T
&END DEBUG

&FORCE_EVAL
  METHOD Quickstep
  STRESS_TENSOR ANALYTICAL
  &DFT
    &KPOINTS
      PARALLEL_GROUP_SIZE -1
      SCHEME MONKHORST-PACK 2 2 2
    &END KPOINTS
    &MGRID
      CUTOFF 400
      REL_CUTOFF 60
    &END MGRID
    &QS
      EPS_DEFAULT 1.0E-10
      METHOD GAPW
    &END QS
    &SCF
      EPS_SCF ${EPS_SCF}
      MAX_SCF 50
      SCF_GUESS ATOMIC
      &MIXING
        ALPHA 0.5
        METHOD BROYDEN_MIXING
      &END MIXING
    &END SCF
    &XC
      &HF
        &INTERACTION_POTENTIAL
          OMEGA 0.33
          POTENTIAL_TYPE MIX_CL
          SCALE_COULOMB 0.19
          SCALE_LONGRANGE 0.46
        &END INTERACTION_POTENTIAL
        &RI_RS
          D_LP_COMPUTATION ANALYTIC
          EPS_FILTER 1.0E-8
          SEPARATE_CORE_VALENCE_BASIS 10.0
          &AUTO_RI
            RI_AO_RATIO 5
          &END AUTO_RI
          &GRID_OPTIMIZATION
            RS_AO_RATIO 10
          &END GRID_OPTIMIZATION
        &END RI_RS
      &END HF
      &XC_FUNCTIONAL NONE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &PRINT
    &FORCES ON
    &END FORCES
    &STRESS_TENSOR ON
    &END STRESS_TENSOR
  &END PRINT
  &SUBSYS
    &CELL
      ABC 3.0 3.1 3.2
      ALPHA_BETA_GAMMA 90.0 90.0 80.0
    &END CELL
    &COORD
      SCALED
      He 0.1 0.2 0.3
      He_diffuse 0.5 0.45 0.55
    &END COORD
    &KIND He
      LEBEDEV_GRID 50
      POTENTIAL ALL
      RADIAL_GRID 50
      &BASIS ORB
        2
        1 0 0 3 1
        38.354936737 0.023814288905
        5.7689081479 0.15490906777
        1.8 0.46998096633
        1 0 0 1 1
        1.0 1.0
      &END BASIS
    &END KIND
    &KIND He_diffuse
      ELEMENT He
      LEBEDEV_GRID 50
      POTENTIAL ALL
      RADIAL_GRID 50
      &BASIS ORB
        2
        1 0 0 1 1
        2.5 1.0
        1 0 0 1 1
        1.2 1.0
      &END BASIS
    &END KIND
  &END SUBSYS
&END FORCE_EVAL
