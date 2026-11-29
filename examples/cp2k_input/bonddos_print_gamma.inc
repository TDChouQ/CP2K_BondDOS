      ! ---- CP2K BondDOS (Gamma-only, no &KPOINTS, OT or diagonalisation): put inside &DFT/&PRINT
      &KS_CSR_WRITE ON
        FILENAME ./cohp_ks
        REAL_SPACE F
        BINARY F
      &END KS_CSR_WRITE
      &S_CSR_WRITE ON
        FILENAME ./cohp_s
        REAL_SPACE F
        BINARY F
      &END S_CSR_WRITE
      ! ADD_LAST NUMERIC + QS_SCF 0: write only once after SCF converges (important for diagonalisation)
      &MO ON
        FILENAME ./cohp_mo
        ADD_LAST NUMERIC
        EIGENVALUES T
        OCCUPATION_NUMBERS T
        COEFFICIENTS T
        NDIGITS 12
        MO_INDEX_RANGE 1 2
        &EACH
          QS_SCF 0
        &END EACH
      &END MO
