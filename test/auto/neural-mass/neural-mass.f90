! Two next-generation neural masses (E and I) for AUTO-07p, in the synchrony Z of each. Typed by
! hand from Coombes & Byrne (arXiv 1607.06251), equations 23 to 27, with the parameters of their
! Figure 5. Forca's model file has the same model in the firing rate and the mean voltage instead,
! so a mistake in either one, or in the change of variables, shows up as a disagreement.

SUBROUTINE FUNC(NDIM, U, ICP, PAR, IJAC, F, DFDU, DFDP)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM, ICP(*), IJAC
  DOUBLE PRECISION, INTENT(IN) :: U(NDIM), PAR(*)
  DOUBLE PRECISION, INTENT(OUT) :: F(NDIM)
  DOUBLE PRECISION, INTENT(INOUT) :: DFDU(NDIM, NDIM), DFDP(NDIM, *)

  ! U: the real and imaginary parts of Z_E and Z_I, then each synaptic conductance g_ab (onto a
  ! from b) and its rate of change, in the order EE, EI, IE, II
  DOUBLE COMPLEX :: ZE, ZI
  DOUBLE PRECISION :: fE, fI
  ZE = DCMPLX(U(1), U(2))
  ZI = DCMPLX(U(3), U(4))
  fE = rate(ZE)
  fI = rate(ZI)
  CALL population(ZE, 20D0, U(5), 10D0, U(7), -8D0, F(1), F(2))
  CALL population(ZI, PAR(1), U(9), 8D0, U(11), -12D0, F(3), F(4))
  CALL synapse(1D0, 1.5D0*fE, U(5), U(6), F(5), F(6))      ! EE
  CALL synapse(0.7D0, 2D0*fI, U(7), U(8), F(7), F(8))      ! EI
  CALL synapse(1.4D0, 1D0*fE, U(9), U(10), F(9), F(10))    ! IE
  CALL synapse(0.4D0, 3D0*fI, U(11), U(12), F(11), F(12))  ! II

CONTAINS

  ! f(Z), equation 23
  DOUBLE PRECISION FUNCTION rate(Z)
    DOUBLE COMPLEX, INTENT(IN) :: Z
    rate = (1 - ABS(Z)**2)/(1 + 2*DBLE(Z) + ABS(Z)**2)
  END FUNCTION rate

  SUBROUTINE population(Z, eta, g1, v1, g2, v2, dx, dy)
    DOUBLE COMPLEX, INTENT(IN) :: Z
    DOUBLE PRECISION, INTENT(IN) :: eta, g1, v1, g2, v2
    DOUBLE PRECISION, INTENT(OUT) :: dx, dy
    DOUBLE PRECISION, PARAMETER :: Delta = 0.5D0
    DOUBLE COMPLEX, PARAMETER :: i = (0D0, 1D0)
    DOUBLE COMPLEX :: dZ
    ! F (equation 24), then G (equation 25) for each of the two synapses
    dZ = -i*(Z - 1)**2/2 + (Z + 1)**2/2*(-Delta + i*eta) &
         + i*(Z + 1)**2/2*(v1*g1 + v2*g2) - (Z**2 - 1)/2*(g1 + g2)
    dx = DBLE(dZ)
    dy = DIMAG(dZ)
  END SUBROUTINE population

  ! Q g = drive, with Q = (1 + (1/alpha) d/dt)^2
  SUBROUTINE synapse(alpha, drive, g, h, dg, dh)
    DOUBLE PRECISION, INTENT(IN) :: alpha, drive, g, h
    DOUBLE PRECISION, INTENT(OUT) :: dg, dh
    dg = h
    dh = alpha**2*(drive - g) - 2*alpha*h
  END SUBROUTINE synapse
END SUBROUTINE FUNC

! The start is the cycle in isola.dat; only the parameter is set here.
SUBROUTINE STPNT(NDIM, U, PAR, T)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM
  DOUBLE PRECISION, INTENT(INOUT) :: U(NDIM), PAR(*)
  DOUBLE PRECISION, INTENT(IN) :: T
  PAR(1) = 25D0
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
