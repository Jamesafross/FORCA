! The FitzHugh–Nagumo neuron for AUTO-07p, a model from FitzHugh (1961) and Nagumo et al.
! (1962). The common textbook form, typed by hand, not generated from Forca's model file: a
! mistake in either one then shows up as a disagreement.

SUBROUTINE FUNC(NDIM, U, ICP, PAR, IJAC, F, DFDU, DFDP)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM, ICP(*), IJAC
  DOUBLE PRECISION, INTENT(IN) :: U(NDIM), PAR(*)
  DOUBLE PRECISION, INTENT(OUT) :: F(NDIM)
  DOUBLE PRECISION, INTENT(INOUT) :: DFDU(NDIM, NDIM), DFDP(NDIM, *)

  ! Write decimals with D0 (4.4D0): a plain 4.4 has only 7 correct digits
  DOUBLE PRECISION, PARAMETER :: a = 0.7D0, b = 0.8D0, eps = 0.3D0
  DOUBLE PRECISION :: v, w, I

  V = U(1)
  w = U(2)
  I = PAR(1)

  F(1) = v - (v**3)/3 - w + I
  F(2) = eps*(v + a - b*w)
END SUBROUTINE FUNC

! The start: a parameter value and (nearly) the steady state there. AUTO corrects the state.
SUBROUTINE STPNT(NDIM, U, PAR, T)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM
  DOUBLE PRECISION, INTENT(INOUT) :: U(NDIM), PAR(*)
  DOUBLE PRECISION, INTENT(IN) :: T
  PAR(1) = 0D0
  U(1) = -1.1994D0
  U(2) = -0.6243D0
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
