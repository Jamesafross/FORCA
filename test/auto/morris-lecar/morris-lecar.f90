! The Morris–Lecar neuron for AUTO-07p. Typed by hand from Rinzel & Ermentrout (1989), not
! generated from Forca's model file: a mistake in either one then shows up as a disagreement.

SUBROUTINE FUNC(NDIM, U, ICP, PAR, IJAC, F, DFDU, DFDP)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM, ICP(*), IJAC
  DOUBLE PRECISION, INTENT(IN) :: U(NDIM), PAR(*)
  DOUBLE PRECISION, INTENT(OUT) :: F(NDIM)
  DOUBLE PRECISION, INTENT(INOUT) :: DFDU(NDIM, NDIM), DFDP(NDIM, *)

  ! Write decimals with D0 (4.4D0): a plain 4.4 has only 7 correct digits
  DOUBLE PRECISION, PARAMETER :: C = 20D0, gL = 2D0, gK = 8D0
  DOUBLE PRECISION, PARAMETER :: VL = -60D0, VCa = 120D0, VK = -84D0
  DOUBLE PRECISION, PARAMETER :: V1 = -1.2D0, V2 = 18D0
  DOUBLE PRECISION :: V, w, current, gCa, V3, V4, phi, m_inf, w_inf, tau_w

  V = U(1)
  w = U(2)
  ! the others are parameters so that morris-lecar.auto can change them
  current = PAR(1)
  gCa = PAR(2)
  V3 = PAR(3)
  V4 = PAR(4)
  phi = PAR(5)

  m_inf = 0.5D0*(1 + TANH((V - V1)/V2))
  w_inf = 0.5D0*(1 + TANH((V - V3)/V4))
  tau_w = 1/COSH((V - V3)/(2*V4))
  F(1) = (current - gL*(V - VL) - gCa*m_inf*(V - VCa) - gK*w*(V - VK))/C
  F(2) = phi*(w_inf - w)/tau_w
END SUBROUTINE FUNC

! The start: a parameter value and (nearly) the steady state there. AUTO corrects the state.
SUBROUTINE STPNT(NDIM, U, PAR, T)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM
  DOUBLE PRECISION, INTENT(INOUT) :: U(NDIM), PAR(*)
  DOUBLE PRECISION, INTENT(IN) :: T
  PAR(1) = 0D0
  PAR(2) = 4.4D0
  PAR(3) = 2D0
  PAR(4) = 30D0
  PAR(5) = 0.04D0
  U(1) = -60.8554D0
  U(2) = 0.0149D0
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
