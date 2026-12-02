C=================================================================
C     IBP_BENCH.F
C
C     Throughput benchmark for the IBP library. Calls IBP_PROBABILITY
C     N times (N read from standard input, default 10 000 000) over a
C     deterministic spread of inputs covering all days, longitudes,
C     F10.7 = 80-200 sfu and local times 18-06 h, and prints the CPU
C     time per call. The sum of the probabilities is printed so the
C     compiler cannot remove the loop. CPU_TIME is a Fortran 95
C     intrinsic, accepted by gfortran -std=legacy; it is used only
C     in this benchmark, not in the library.
C
C     Build (from this folder):
C       (cd ../ibp_single_model_share && make libibp.a)
C       gfortran -std=legacy -O2 ibp_bench.f \
C         -L../ibp_single_model_share -libp -o ibp_bench
C     Run (ibp_coefficients.txt must be in the current folder):
C       echo 10000000 | ./ibp_bench
C=================================================================
      PROGRAM IBPBEN
      IMPLICIT NONE
      INTEGER N, I, IER, IDOY
      DOUBLE PRECISION ALON, F107, T, PROB, PSUM, T0, T1
      LOGICAL WD, WF, WY
      EXTERNAL IBP_INIT, IBP_PROBABILITY

      N = 10000000
      READ (*, *, END=10, ERR=10) N
   10 CONTINUE

      CALL IBP_INIT('ibp_coefficients.txt', IER)
      IF (IER .NE. 0) THEN
         PRINT *, 'ERROR: IBP_INIT failed, IER =', IER
         STOP 1
      END IF

      PSUM = 0.0D0
      CALL CPU_TIME(T0)
      DO 20 I = 1, N
         IDOY = 1 + MOD(7*I, 365)
         ALON = -180.0D0 + DBLE(MOD(13*I, 3600)) * 0.1D0
         F107 = 80.0D0 + DBLE(MOD(3*I, 121))
         T    = 18.0D0 + DBLE(MOD(I, 120)) * 0.1D0
         CALL IBP_PROBABILITY(IDOY, ALON, F107, T, PROB, IER,
     +                        WD, WF, WY)
         PSUM = PSUM + PROB
   20 CONTINUE
      CALL CPU_TIME(T1)

      WRITE (*, '(A,I10)')     ' calls            :', N
      WRITE (*, '(A,F10.3)')   ' CPU time (s)     :', T1 - T0
      WRITE (*, '(A,F10.4)')   ' time per call(us):',
     +     1.0D6 * (T1 - T0) / DBLE(N)
      WRITE (*, '(A,F14.1)')   ' calls per second :',
     +     DBLE(N) / MAX(T1 - T0, 1.0D-9)
      WRITE (*, '(A,F14.4)')   ' checksum (sum P) :', PSUM
      END
