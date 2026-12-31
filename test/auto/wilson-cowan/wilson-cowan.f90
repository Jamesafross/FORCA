! The Wilson–Cowan populations for AUTO-07p. Typed by hand from Wilson & Cowan (1972), not
! generated from Forca's model file: a mistake in either one then shows up as a disagreement.

SUBROUTINE FUNC(NDIM, U, ICP, PAR, IJAC, F, DFDU, DFDP)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM, ICP(*), IJAC
  DOUBLE PRECISION, INTENT(IN) :: U(NDIM), PAR(*)
  DOUBLE PRECISION, INTENT(OUT) :: F(NDIM)
  DOUBLE PRECISION, INTENT(INOUT) :: DFDU(NDIM, NDIM), DFDP(NDIM, *)

  DOUBLE PRECISION, PARAMETER :: c1 = 16D0, c2 = 12D0, c3 = 15D0, c4 = 3D0
  DOUBLE PRECISION, PARAMETER :: aE = 1.3D0, thetaE = 4D0, aI = 2D0, thetaI = 3.7D0
  DOUBLE PRECISION :: E, I, P, Q, SE, SI, kE, kI

  E = U(1)
  I = U(2)
  P = PAR(1)
  Q = PAR(2)

  ! The sigmoids are shifted so that S(0) = 0; k is their largest value. The refractory
  ! periods and time constants are 1.
  SE = 1/(1 + EXP(-aE*(c1*E - c2*I + P - thetaE))) - 1/(1 + EXP(aE*thetaE))
  SI = 1/(1 + EXP(-aI*(c3*E - c4*I + Q - thetaI))) - 1/(1 + EXP(aI*thetaI))
  kE = 1 - 1/(1 + EXP(aE*thetaE))
  kI = 1 - 1/(1 + EXP(aI*thetaI))
  F(1) = -E + (kE - E)*SE
  F(2) = -I + (kI - I)*SI
END SUBROUTINE FUNC

! The start: a parameter value and (nearly) the steady state there. AUTO corrects the state.
SUBROUTINE STPNT(NDIM, U, PAR, T)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM
  DOUBLE PRECISION, INTENT(INOUT) :: U(NDIM), PAR(*)
  DOUBLE PRECISION, INTENT(IN) :: T
  PAR(1) = 0D0
  PAR(2) = -0.5D0
  U(1) = 0D0
  U(2) = 0D0
END SUBROUTINE STPNT

! AUTO needs these to exist; they stay empty for an ODE without boundary conditions.
SUBROUTINE BCND
END SUBROUTINE BCND
SUBROUTINE ICND
END SUBROUTINE ICND
SUBROUTINE FOPT
END SUBROUTINE FOPT
SUBROUTINE PVLS
END SUBROUTINE PVLS
