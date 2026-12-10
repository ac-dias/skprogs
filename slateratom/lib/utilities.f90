!> Module that provides common utilities used by the slateratom program.
module utilities

  use common_accuracy, only : dp

  implicit none
  private

  public :: check_convergence, check_electron_number
  public :: vector_length, fak, zeroOutCpotOfEmptyDensitySpinChannels

  !> largest argument of the factorial table (170! is the largest finite double)
  integer, parameter :: maxFakTable = 170

  !> factorials 0! .. 170!: each value is the product 1 * 2 * ... * n in the order of the loop in fak(),
  !! written with enough digits to give that double exactly (fak is called ~10^8 times per atom)
  real(dp), parameter :: fakTable(0:maxFakTable) = [&
      & 1.0e0_dp, 1.0e0_dp, 2.0e0_dp, 6.0e0_dp,&
      & 24.0e0_dp, 120.0e0_dp, 720.0e0_dp, 5040.0e0_dp,&
      & 40320.0e0_dp, 362880.0e0_dp, 3628800.0e0_dp, 39916800.0e0_dp,&
      & 479001600.0e0_dp, 6227020800.0e0_dp, 87178291200.0e0_dp, 1307674368000.0e0_dp,&
      & 20922789888000.0e0_dp, 355687428096000.0e0_dp, 6402373705728000.0e0_dp, 1.21645100408832e17_dp,&
      & 2.43290200817664e18_dp, 5.109094217170944e19_dp, 1.1240007277776077e21_dp, 2.585201673888498e22_dp,&
      & 6.204484017332394e23_dp, 1.5511210043330986e25_dp, 4.0329146112660565e26_dp, 1.0888869450418352e28_dp,&
      & 3.0488834461171384e29_dp, 8.841761993739701e30_dp, 2.6525285981219103e32_dp, 8.222838654177922e33_dp,&
      & 2.631308369336935e35_dp, 8.683317618811886e36_dp, 2.9523279903960412e38_dp, 1.0333147966386144e40_dp,&
      & 3.719933267899012e41_dp, 1.3763753091226343e43_dp, 5.23022617466601e44_dp, 2.0397882081197442e46_dp,&
      & 8.159152832478977e47_dp, 3.3452526613163803e49_dp, 1.4050061177528798e51_dp, 6.041526306337383e52_dp,&
      & 2.6582715747884485e54_dp, 1.1962222086548019e56_dp, 5.5026221598120885e57_dp, 2.5862324151116818e59_dp,&
      & 1.2413915592536073e61_dp, 6.082818640342675e62_dp, 3.0414093201713376e64_dp, 1.5511187532873822e66_dp,&
      & 8.065817517094388e67_dp, 4.2748832840600255e69_dp, 2.308436973392414e71_dp, 1.2696403353658276e73_dp,&
      & 7.109985878048635e74_dp, 4.052691950487722e76_dp, 2.350561331282879e78_dp, 1.3868311854568986e80_dp,&
      & 8.320987112741392e81_dp, 5.075802138772248e83_dp, 3.146997326038794e85_dp, 1.98260831540444e87_dp,&
      & 1.2688693218588417e89_dp, 8.247650592082472e90_dp, 5.443449390774431e92_dp, 3.647111091818868e94_dp,&
      & 2.4800355424368305e96_dp, 1.711224524281413e98_dp, 1.197857166996989e100_dp, 8.504785885678622e101_dp,&
      & 6.123445837688608e103_dp, 4.4701154615126834e105_dp, 3.3078854415193856e107_dp, 2.480914081139539e109_dp,&
      & 1.8854947016660498e111_dp, 1.4518309202828584e113_dp, 1.1324281178206295e115_dp, 8.946182130782973e116_dp,&
      & 7.156945704626378e118_dp, 5.797126020747366e120_dp, 4.75364333701284e122_dp, 3.945523969720657e124_dp,&
      & 3.314240134565352e126_dp, 2.8171041143805494e128_dp, 2.4227095383672724e130_dp, 2.107757298379527e132_dp,&
      & 1.8548264225739836e134_dp, 1.6507955160908452e136_dp, 1.4857159644817607e138_dp, 1.3520015276784023e140_dp,&
      & 1.24384140546413e142_dp, 1.1567725070816409e144_dp, 1.0873661566567424e146_dp, 1.0329978488239052e148_dp,&
      & 9.916779348709491e149_dp, 9.619275968248206e151_dp, 9.426890448883242e153_dp, 9.33262154439441e155_dp,&
      & 9.33262154439441e157_dp, 9.425947759838354e159_dp, 9.614466715035121e161_dp, 9.902900716486175e163_dp,&
      & 1.0299016745145622e166_dp, 1.0813967582402903e168_dp, 1.1462805637347078e170_dp, 1.2265202031961373e172_dp,&
      & 1.3246418194518284e174_dp, 1.4438595832024928e176_dp, 1.5882455415227421e178_dp, 1.7629525510902437e180_dp,&
      & 1.9745068572210728e182_dp, 2.2311927486598123e184_dp, 2.543559733472186e186_dp, 2.925093693493014e188_dp,&
      & 3.3931086844518965e190_dp, 3.969937160808719e192_dp, 4.6845258497542883e194_dp, 5.574585761207603e196_dp,&
      & 6.689502913449124e198_dp, 8.09429852527344e200_dp, 9.875044200833598e202_dp, 1.2146304367025325e205_dp,&
      & 1.5061417415111404e207_dp, 1.8826771768889254e209_dp, 2.372173242880046e211_dp, 3.012660018457658e213_dp,&
      & 3.8562048236258025e215_dp, 4.9745042224772855e217_dp, 6.466855489220472e219_dp, 8.471580690878817e221_dp,&
      & 1.118248651196004e224_dp, 1.4872707060906852e226_dp, 1.992942746161518e228_dp, 2.6904727073180495e230_dp,&
      & 3.659042881952547e232_dp, 5.01288874827499e234_dp, 6.917786472619486e236_dp, 9.615723196941086e238_dp,&
      & 1.346201247571752e241_dp, 1.89814375907617e243_dp, 2.6953641378881614e245_dp, 3.8543707171800706e247_dp,&
      & 5.550293832739301e249_dp, 8.047926057471987e251_dp, 1.17499720439091e254_dp, 1.7272458904546376e256_dp,&
      & 2.5563239178728637e258_dp, 3.808922637630567e260_dp, 5.7133839564458505e262_dp, 8.627209774233235e264_dp,&
      & 1.3113358856834518e267_dp, 2.006343905095681e269_dp, 3.089769613847349e271_dp, 4.789142901463391e273_dp,&
      & 7.47106292628289e275_dp, 1.1729568794264138e278_dp, 1.8532718694937338e280_dp, 2.946702272495037e282_dp,&
      & 4.714723635992059e284_dp, 7.590705053947215e286_dp, 1.2296942187394488e289_dp, 2.0044015765453015e291_dp,&
      & 3.2872185855342945e293_dp, 5.423910666131586e295_dp, 9.003691705778433e297_dp, 1.5036165148649983e300_dp,&
      & 2.526075744973197e302_dp, 4.2690680090047027e304_dp, 7.257415615307994e306_dp]


contains

  pure subroutine zeroOutCpotOfEmptyDensitySpinChannels(rho, vc)

    !> density on grid
    real(dp), intent(in) :: rho(:,:)

    !> correlation potential on grid, shape: (nSpin, nGridPoints)
    real(dp), intent(inout) :: vc(:,:)

    !! maximum density in up/down channels
    real(dp) :: maxSpinUp, maxSpinDn

    maxSpinUp = maxval(abs(rho(:, 1)))
    maxSpinDn = maxval(abs(rho(:, 2)))

    if (maxSpinUp < 1e-16_dp) vc(1, :) = 0.0_dp
    if (maxSpinDn < 1e-16_dp) vc(2, :) = 0.0_dp

  end subroutine zeroOutCpotOfEmptyDensitySpinChannels


  !> Checks SCF convergence by comparing new and old potential.
  pure subroutine check_convergence(pot_old, pot_new, max_l, problemsize, scftol, iScf, change_max,&
      & tConverged)

    !> old and new potential to compare
    real(dp), intent(in) :: pot_old(:,0:,:,:), pot_new(:,0:,:,:)

    !> maximum angular momentum
    integer, intent(in) :: max_l

    !> size of the problem at hand
    integer, intent(in) :: problemsize

    !> scf tolerance, i.e. convergence criteria
    real(dp), intent(in) :: scftol

    !> current SCF step
    integer, intent(in) :: iScf

    !> obtained maximum change in potential
    real(dp), intent(out) :: change_max

    !> true, if SCF converged
    logical, intent(out) :: tConverged

    !> auxiliary variables
    integer ii, jj, kk, ll

    change_max = 0.0_dp

    if (iScf < 3) then
      tConverged = .false.
    end if

    do ii = 1, 2
      do jj = 0, max_l
        do kk = 1, problemsize
          do ll = 1, problemsize
            change_max = max(change_max, abs(pot_old(ii, jj, kk, ll) - pot_new(ii, jj, kk, ll)))
          end do
        end do
      end do
    end do

    if (change_max < scftol) then
      tConverged = .true.
    else
      tConverged = .false.
    end if

  end subroutine check_convergence


  !> Checks conservation of electron number during SCF. If this fluctuates you are in deep trouble.
  subroutine check_electron_number(cof, ss, occ, max_l, num_alpha, poly_order, problemsize)

    !> wavefunction coefficients
    real(dp), intent(in) :: cof(:,0:,:,:)

    !> overlap supervector
    real(dp), intent(in) :: ss(0:,:,:)

    !> occupation numbers
    real(dp), intent(in) :: occ(:,0:,:)

    !> maximum angular momentum
    integer, intent(in) :: max_l

    !> number of exponents in each shell
    integer, intent(in) :: num_alpha(0:)

    !> highest polynomial order + l in each shell
    integer, intent(in) :: poly_order(0:)

    !> size of the problem at hand
    integer, intent(in) :: problemsize

    !> actual number of electrons during SCF
    real(dp) :: electron_number

    !> auxiliary variables
    integer :: ii, jj, kk, ll, mm, nn, oo, pp, qq

    ! get actual number per shell by multiplying dens matrix and overlap
    do mm = 1, 2
      do ii = 0, max_l
        do qq = 1, problemsize
          electron_number = 0.0_dp
          ll = 0
          do jj = 1, num_alpha(ii)
            do kk = 1, poly_order(ii)
              ll = ll + 1
              pp = 0
              do nn = 1, num_alpha(ii)
                do oo = 1, poly_order(ii)
                  pp = pp + 1

                  electron_number = electron_number + occ(mm, ii, qq)&
                      & * cof(mm, ii, ll, qq) * cof(mm, ii, pp, qq) * ss(ii, ll, pp)

                end do
              end do
            end do
          end do

          if (abs(occ(mm, ii, qq) - electron_number) > 1.0e-08_dp) then
            write(*,*) 'Electron number fluctuation', occ(mm, ii, qq) - electron_number
          end if

        end do
      end do
    end do

  end subroutine check_electron_number


  !> Calculates the Euclidean vector norm.
  pure function vector_length(vector) result(norm)

    !> vector to calculate the Euclidean norm for
    real(dp), intent(in) :: vector(:)

    !> norm of vector
    real(dp) :: norm

    norm = norm2(vector)

  end function vector_length


  !> Calculates the factorial of nn.
  pure function fak(nn)

    !> integer argument to calculate factorial for
    integer, intent(in) :: nn

    !> resulting factorial
    real(dp) :: fak

    !> auxiliary variable
    integer :: ii

    if (nn >= 0 .and. nn <= maxFakTable) then
      fak = fakTable(nn)
      return
    end if

    fak = 1.0_dp

    do ii = 1, nn
      fak = fak * real(ii, dp)
    end do

  end function fak

end module utilities
