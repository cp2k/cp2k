&GLOBAL
  PRINT_LEVEL MEDIUM
  PROJECT ${PROJECT}
  RUN_TYPE ENERGY
&END GLOBAL

&FORCE_EVAL
  METHOD Quickstep
  &DFT
    BASIS_SET_FILE_NAME BASIS_RI_AUG_MOLOPT_ae
    POTENTIAL_FILE_NAME ALL_POTENTIALS
    SORT_BASIS EXP
    &KPOINTS
      GAMMA_CENTERED ${GAMMA_CENTERED_MESH}
      PARALLEL_GROUP_SIZE -1
      SCHEME MONKHORST-PACK 2 2 1
    &END KPOINTS
    &MGRID
      CUTOFF 100
      REL_CUTOFF 30
    &END MGRID
    &QS
      EPS_DEFAULT 1.0E-10
      EPS_PGF_ORB 1.0E-10
      METHOD GAPW
    &END QS
    &SCF
      ADDED_MOS -1
      EPS_EIGVAL 1.0E-12
      EPS_SCF 1.0E-6
      MAX_SCF 500
      SCF_GUESS ATOMIC
      &MIXING
        ALPHA 0.4
        BETA 1.5
        METHOD BROYDEN_MIXING
        NBROYDEN 8
      &END MIXING
      &PRINT
        &RESTART OFF
        &END RESTART
      &END PRINT
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &PROPERTIES
    &BANDSTRUCTURE
      # (1/4, 0, 0) is not a k point of the SCF mesh: Σˣ needs the q → 0 term of the steep functions there
      &BANDSTRUCTURE_PATH
        NPOINTS 1
        SPECIAL_POINT GAMMA 0 0 0
        SPECIAL_POINT Q 0.25 0 0
      &END BANDSTRUCTURE_PATH
      &GW
        EPS_FILTER 1.0E-10
        FREQ_MAX_FIT 27.211
        # The Li 1s band (about 45 eV below the valence band maximum) is a core band. The contracted
        # s function of Li with exponents above 5 bohr^-2 is a core function: it never enters the RI-RS grid.
        # The second s function of Li mixes exponents above and below 5 bohr^-2: its diffuse part enters
        # the RI-RS grid, its steep part is treated in the one-centre terms of the exchange self-energy.
        FROZEN_CORE_BELOW_VBM [eV] 30
        NUM_TIME_FREQ_POINTS ${N_TIME_FREQ}
        SEPARATE_CORE_VALENCE_BASIS 5.0
        &RI_RS
          TIKHONOV 1.0E-8
          &AUTO_RI
          &END AUTO_RI
        &END RI_RS
      &END GW
    &END BANDSTRUCTURE
  &END PROPERTIES
  &SUBSYS
    &CELL
      ABC 6.0 6.0 6.0
      PERIODIC XYZ
    &END CELL
    &COORD
      Li 2.2 3.0 3.0
      H 3.8 3.0 3.0
    &END COORD
    &KIND Li
      POTENTIAL ALL
      &BASIS ORB
        4
        1 0 0 3 1
        266.2778552 0.0062505
        40.0697834 0.0459719
        9.0559944 0.1951490
        1 0 0 3 1
        15.0000000 -0.1500000
        2.4503009 1.0000000
        1.2000000 0.1000000
        1 0 0 2 2
        0.7220957 1.0 0.0
        0.2500000 0.0 1.0
        1 1 1 1 1
        0.2000000 1.0
      &END BASIS
    &END KIND
    &KIND H
      POTENTIAL ALL
      &BASIS ORB
        2
        1 0 0 3 3
        1.9622572 1.0 0.0 0.0
        0.4445380 0.0 1.0 0.0
        0.1219496 0.0 0.0 1.0
        1 1 1 1 1
        0.8000000 1.0
      &END BASIS
    &END KIND
  &END SUBSYS
&END FORCE_EVAL
