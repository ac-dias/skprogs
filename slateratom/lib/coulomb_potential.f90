!> Module that serves output purposes during SCF, except in the ZORA case,
!! but even then the Coulomb matrix (J supermatrix) elements are calculated directly.
module coulomb_potential

  use common_accuracy, only : dp
  use integration, only : exp_int, exp_int_all
  use core_overlap, only : v

  implicit none
  private

  public :: cou_pot


contains

  !> Calculates Coulomb potential on arbitraty set of points,
  !! by an analytical evaluation of the integrals indicated.
  !!                _                                         _
  !!               |                                           |
  !!               | 1  r      2            rmax               |
  !!  V(r)= 4*PI * | - int * r' * rho(r') + int  r' * rho (r') |
  !!               | r  0                    r                 |
  !!               |_                                         _|
  !!                          help1                help2
  subroutine cou_pot(ptot, max_l, num_alpha, poly_order, alpha, problemsize, num_mesh_points,&
      & abcissa, cpot)

    !> total density matrix supervector (spins summed up)
    real(dp), intent(in) :: ptot(0:,:,:)

    !> maximum angular momentum
    integer, intent(in) :: max_l

    !> number of exponents in each shell
    integer, intent(in) :: num_alpha(0:)

    !> highest polynomial order + l in each shell
    integer, intent(in) :: poly_order(0:)

    !> basis exponents
    real(dp), intent(in) :: alpha(0:,:)

    !> maximum size of the eigenproblem
    integer, intent(in) :: problemsize

    !> number of numerical integration points
    integer, intent(in) :: num_mesh_points

    !> numerical integration abcissas
    real(dp), intent(in) :: abcissa(:)

    !> coulomb potential on mesh
    real(dp), intent(out) :: cpot(:)

    !> auxiliary variables
    integer :: ii, jj, kk, ll, mm, nn, oo, pp, nlp, nlq
    real(dp) :: alpha1
    real(dp), allocatable :: help1(:,:,:,:), help2(:,:,:,:)

    !> exp_int(alpha1, power, abcissa(pp)) for all powers and points, and at r = 0
    real(dp), allocatable :: ei(:,:), ei0(:)

    !> largest power of exp_int
    integer :: pmax

    allocate(help1(num_mesh_points, 0:max_l, problemsize, problemsize))
    allocate(help2(num_mesh_points, 0:max_l, problemsize, problemsize))

    help1(:,:,:,:) = 0.0_dp
    help2(:,:,:,:) = 0.0_dp
    cpot(:) = 0.0_dp

    ! get integrals for pairs of basis functions; exp_int depends only on the exponent pair and the
    ! power, so all powers are taken from one recursion per exponent pair and point (same values)
    pmax = 2 * maxval(poly_order) + 2 * max_l
    allocate(ei(0:pmax, num_mesh_points), ei0(0:pmax))

    do ii = 0, max_l
      do jj = 1, num_alpha(ii)
        do mm = 1, num_alpha(ii)

          ! exp_int has no notion of implicit "-" of alpha
          alpha1 = -(alpha(ii, jj) + alpha(ii, mm))
          do pp = 0, 2 * (poly_order(ii) + ii)
            ei0(pp) = exp_int(alpha1, pp, 0.0_dp)
          end do
          do pp = 1, num_mesh_points
            call exp_int_all(alpha1, 2 * (poly_order(ii) + ii), abcissa(pp), ei(:, pp))
          end do

          do kk = 1, poly_order(ii)
            ll = (jj - 1) * poly_order(ii) + kk
            nlp = kk + ii
            do nn = 1, poly_order(ii)
              oo = (mm - 1) * poly_order(ii) + nn
              nlq = nn + ii

              ! integrals as indicated in comment, no normalization
              do pp = 1, num_mesh_points
                help1(pp, ii, ll, oo) = (ei(nlp + nlq, pp) - ei0(nlp + nlq)) / abcissa(pp)
                help2(pp, ii, ll, oo) = - ei(nlp + nlq - 1, pp)
              end do

              ! add normalization of basis functions
              ! watch out for 2**(nlp+nlq+1) needed because variable integration ranges
              help1(:, ii, ll, oo) = help1(:, ii, ll, oo) * real(2**(nlp + nlq + 1), dp)&
                  & / sqrt(v(alpha(ii, jj), 2 * nlp) * v(alpha(ii, mm), 2 * nlq))
              help2(:, ii, ll, oo) = help2(:, ii, ll, oo) * real(2**(nlp + nlq + 1), dp)&
                  & / sqrt(v(alpha(ii, jj), 2 * nlp) * v(alpha(ii, mm), 2 * nlq))

            end do
          end do

        end do
      end do
    end do

    ! now actually get potential, multiply with density matrix
    do pp = 1, num_mesh_points
      do ii = 0, max_l
        ll = 0
        do jj = 1, num_alpha(ii)
          do kk = 1, poly_order(ii)
            ll = ll + 1
            oo = 0
            do mm = 1, num_alpha(ii)
              do nn = 1, poly_order(ii)
                oo = oo + 1
                cpot(pp) = cpot(pp) + ptot(ii, ll, oo)&
                    & * (help1(pp, ii, ll, oo) + help2(pp, ii, ll, oo))
              end do
            end do
          end do
        end do
      end do
    end do

  end subroutine cou_pot

end module coulomb_potential
