! SPDX-License-Identifier: BSD-3-Clause
!
! VUMAT for high-velocity sphere-on-plate impact (steel sphere, 6061-T6 plate).
! Units: SI (m, kg, s, Pa, K, J/kg).  Stresses are corotational Cauchy stress,
! shear strain components are TENSOR strains (11,22,33,23,13,12 ordering is
! irrelevant here: only contractions are used, with shear terms doubled).
!
! props(1) = model id
!   1 : target, Johnson-Cook strength + Mie-Gruneisen EOS + JC damage
!   2 : projectile, bilinear isotropic J2 (LS-DYNA MAT_003 with BETA=1)
!
! model 1 props
!   2 G   3 (unused K)  4 A   5 B   6 C   7 n   8 m   9 rate0
!  10 Tref 11 Tmelt 12 rho0 13 beta_heat 14 Cp
!  15 C0  16 S1  17 S2  18 S3  19 Gamma0  20 a
!  21-25 D1..D5 (triaxiality eta = sigma_mean/q, tension positive)
!  26 pmin intact (tension cutoff, <=0)   27 pmin failed (<=0)
!  28 efmin (lower bound of failure strain)  29 damage on (1) / off (0)
! model 2 props
!   2 G   3 K   4 sigy  5 Hp (plastic-strain hardening modulus)  12 rho0
!  15-20 C0 S1 S2 S3 Gamma0 a: optional Mie-Gruneisen EOS (used when C0 > 0;
!        otherwise p = -K ln J).  No tension cutoff, as for MAT_003.
!
! state: 1 init  2 eqps  3 T  4 damage  5 failed  6 e (J/kg)
!        7 pressure  8 triaxiality  9 effective total strain rate  10 q
!        11 J_eos: volume ratio integrated from the strain increments,
!           J_eos(n+1) = J_eos(n) * exp(tr d_eps).  The EOS and the energy use
!           J_eos, not det(F): a host that re-references F (e.g. after PD bond
!           loss) then cannot create pressure without compression work.
!
! Choices that differ from the bundled JohnsonCook.f90 (see docs/impact.md):
!  * rate = sqrt(2/3 d:d) of the TOTAL strain-rate tensor (VP=0), clipped so
!    that rate/rate0 >= 1 (no strength reduction below the reference rate).
!  * no yield-history floor; yield uses temperature at the start of the step.
!  * plastic work = sigma_y(new) * d_ep (consistent with the radial return);
!    dT = beta * dWp / (rho * Cp) with the current density.
!  * pressure from Mie-Gruneisen (LS-DYNA form) with the total specific internal
!    energy e integrated by a trapezoidal rule that is solved in closed form.
!  * damage D += d_ep / eps_f; D>=1 latches failure: deviatoric stress = 0,
!    EOS pressure retained with a separate tension cutoff (IEROD=3 analogue).
!  * the first increment is NOT skipped.
subroutine vumat(nblock, ndir, nshr, nstatev, nfieldv, nprops, jInfoArray, &
                 stepTime, totalTime, dtArray, cmname, coordMp, charLength, &
                 props, density, strainInc, relSpinInc, tempOld, stretchOld, &
                 defgradOld, fieldOld, stressOld, stateOld, enerInternOld, &
                 enerInelasOld, tempNew, stretchNew, defgradNew, fieldNew, &
                 stressNew, stateNew, enerInternNew, enerInelasNew)
  implicit none
  integer, intent(in) :: nblock, ndir, nshr, nstatev, nfieldv, nprops
  integer, intent(in) :: jInfoArray(*)
  double precision, intent(in) :: stepTime, totalTime, dtArray(*)
  character(len=80), intent(in) :: cmname
  double precision, intent(in) :: coordMp(nblock,*), charLength(nblock)
  double precision, intent(in) :: props(nprops), density(nblock)
  double precision, intent(in) :: strainInc(nblock,ndir+nshr)
  double precision, intent(in) :: relSpinInc(nblock,nshr)
  double precision, intent(in) :: tempOld(nblock)
  double precision, intent(in) :: stretchOld(nblock,ndir+nshr)
  double precision, intent(in) :: defgradOld(nblock,ndir+2*nshr)
  double precision, intent(in) :: fieldOld(nblock,nfieldv)
  double precision, intent(in) :: stressOld(nblock,ndir+nshr)
  double precision, intent(in) :: stateOld(nblock,nstatev)
  double precision, intent(in) :: enerInternOld(nblock), enerInelasOld(nblock)
  double precision, intent(out) :: tempNew(nblock)
  double precision, intent(out) :: stretchNew(nblock,ndir+nshr)
  double precision, intent(in) :: defgradNew(nblock,ndir+2*nshr)   ! input, as in Abaqus
  double precision, intent(out) :: fieldNew(nblock,nfieldv)
  double precision, intent(out) :: stressNew(nblock,ndir+nshr)
  double precision, intent(out) :: stateNew(nblock,nstatev)
  double precision, intent(out) :: enerInternNew(nblock), enerInelasNew(nblock)

  integer :: k, model, it
  double precision :: dt, g, bulk, rho0, jOld, jNew, jMid, rhoMid, rho, muC
  double precision :: de(6), dedev(6), sOld(6), sTr(6), sNew(6), sAvg(6)
  double precision :: trde, pOld, pNew, pH, gam, eOld, eStar, eNew, devWork
  double precision :: qTr, qNew, rate, rateStar, ep, dep, lo, hi, mid, f
  double precision :: temp, thetaFac, yNew, dWp, dmg, failed, eta, epsF, pmin
  double precision :: tStar

  if (ndir /= 3 .or. nshr /= 3) stop "JcEosImpact requires ndir=3,nshr=3"
  if (nstatev < 11) stop "JcEosImpact requires nstatev >= 11"
  model = nint(props(1))
  dt = dtArray(1)

  do k = 1, nblock
    stateNew(k,:) = stateOld(k,:)
    stretchNew(k,:) = stretchOld(k,:)
    if (nfieldv > 0) fieldNew(k,:) = fieldOld(k,:)
    enerInelasNew(k) = enerInelasOld(k)

    if (stateOld(k,1) == 0.0d0) then
      stateNew(k,1) = 1.0d0
      stateNew(k,2:10) = 0.0d0
      stateNew(k,11) = 1.0d0
      if (model == 1) then
        stateNew(k,3) = props(10)
      else
        stateNew(k,3) = tempOld(k)
      end if
    end if

    rho0 = props(12)
    g = props(2)
    de = strainInc(k,:)
    trde = de(1) + de(2) + de(3)
    jOld = stateNew(k,11)
    jNew = jOld * exp(trde)
    if (jNew <= 0.0d0 .or. det9(defgradNew(k,:)) <= 0.0d0) then
      ! Inverted point: no stress, flag it as failed.  The host reports these.
      stressNew(k,:) = 0.0d0
      stateNew(k,5) = 2.0d0
      enerInternNew(k) = enerInternOld(k)
      tempNew(k) = stateNew(k,3)
      cycle
    end if
    jMid = 0.5d0 * (jOld + jNew)
    rhoMid = rho0 / jMid
    rho = rho0 / jNew
    muC = 1.0d0 / jNew - 1.0d0

    dedev = de
    dedev(1:3) = de(1:3) - trde / 3.0d0
    pOld = -(stressOld(k,1) + stressOld(k,2) + stressOld(k,3)) / 3.0d0
    sOld = stressOld(k,:)
    sOld(1:3) = sOld(1:3) + pOld
    rate = sqrt(2.0d0 / 3.0d0 * ddot6(de, de)) / dt

    ep = stateNew(k,2)
    temp = stateNew(k,3)
    dmg = stateNew(k,4)
    failed = stateNew(k,5)
    eOld = stateNew(k,6)
    dep = 0.0d0
    dWp = 0.0d0

    sTr = sOld + 2.0d0 * g * dedev
    qTr = sqrt(1.5d0 * ddot6(sTr, sTr))

    if (model == 1) then
      rateStar = max(rate / props(9), 1.0d0)
      tStar = min(1.0d0, max(0.0d0, (temp - props(10)) / (props(11) - props(10))))
      thetaFac = 1.0d0 - tStar**props(8)
      if (failed /= 0.0d0 .or. thetaFac <= 0.0d0) then
        sNew = 0.0d0
        qNew = 0.0d0
      else if (qTr <= jcY(ep)) then
        sNew = sTr
        qNew = qTr
      else
        lo = 0.0d0
        hi = qTr / (3.0d0 * g)
        do it = 1, 80
          mid = 0.5d0 * (lo + hi)
          f = qTr - 3.0d0 * g * mid - jcY(ep + mid)
          if (f > 0.0d0) then
            lo = mid
          else
            hi = mid
          end if
          if (hi - lo <= 1.0d-14 * max(1.0d0, hi)) exit
        end do
        dep = 0.5d0 * (lo + hi)
        yNew = jcY(ep + dep)
        sNew = sTr * (1.0d0 - 3.0d0 * g * dep / qTr)
        qNew = qTr - 3.0d0 * g * dep
        dWp = yNew * dep                       ! J/m^3 (current volume)
        temp = temp + props(13) * dWp / (rho * props(14))
        if (props(29) /= 0.0d0) then
          eta = -pOld / max(qNew, 1.0d0)
          epsF = (props(21) + props(22) * exp(min(50.0d0, props(23) * eta))) * &
                 (1.0d0 + props(24) * log(rateStar)) * (1.0d0 + props(25) * tStar)
          epsF = max(epsF, props(28))
          dmg = dmg + dep / epsF
          if (dmg >= 1.0d0) then
            dmg = 1.0d0
            failed = 1.0d0
            sNew = 0.0d0
            qNew = 0.0d0
          end if
        end if
      end if
      ep = ep + dep
      call mieGruneisen()
      if (failed /= 0.0d0) then
        pmin = props(27)
      else
        pmin = props(26)
      end if
    else
      ! model 2: bilinear isotropic hardening, closed-form radial return
      if (qTr > props(4) + props(5) * ep) then
        dep = (qTr - props(4) - props(5) * ep) / (3.0d0 * g + props(5))
        sNew = sTr * (1.0d0 - 3.0d0 * g * dep / qTr)
        qNew = qTr - 3.0d0 * g * dep
        dWp = (props(4) + props(5) * (ep + dep)) * dep
      else
        sNew = sTr
        qNew = qTr
      end if
      ep = ep + dep
      if (props(15) > 0.0d0) then
        ! LS-DYNA *EOS_GRUNEISEN on the projectile part (C0 > 0): no tension cutoff.
        call mieGruneisen()
      else
        bulk = props(3)
        gam = 0.0d0
        pH = -bulk * log(jNew)
      end if
      pmin = -huge(1.0d0)
      tStar = 0.0d0
      eta = 0.0d0
    end if

    ! Energy and pressure: trapezoidal rule, closed form in pNew.
    sAvg = 0.5d0 * (sOld + sNew)
    devWork = ddot6(sAvg, dedev)
    eStar = eOld + (devWork - 0.5d0 * pOld * trde) / rhoMid
    pNew = (pH + gam * eStar) / (1.0d0 + 0.5d0 * gam * trde / rhoMid)
    pNew = max(pNew, pmin)
    eNew = eStar - 0.5d0 * pNew * trde / rhoMid

    stressNew(k,:) = sNew
    stressNew(k,1:3) = sNew(1:3) - pNew
    enerInternNew(k) = eNew
    enerInelasNew(k) = enerInelasOld(k) + dWp / rho
    stateNew(k,2) = ep
    stateNew(k,3) = temp
    stateNew(k,4) = dmg
    stateNew(k,5) = failed
    stateNew(k,6) = eNew
    stateNew(k,7) = pNew
    if (qNew > 0.0d0) then
      stateNew(k,8) = -pNew / qNew
    else
      stateNew(k,8) = 0.0d0
    end if
    stateNew(k,9) = rate
    stateNew(k,10) = qNew
    stateNew(k,11) = jNew
    tempNew(k) = temp
  end do

contains

  ! Mie-Gruneisen, LS-DYNA form (props 15-20 = C0 S1 S2 S3 Gamma0 a);
  ! E = rho0 * e is energy per reference volume.  Sets pH and gam.
  subroutine mieGruneisen()
    gam = (props(19) + props(20) * muC) * rho0
    if (muC > 0.0d0) then
      pH = rho0 * props(15)**2 * muC * (1.0d0 + (1.0d0 - 0.5d0 * props(19)) * muC &
           - 0.5d0 * props(20) * muC**2) / (1.0d0 - (props(16) - 1.0d0) * muC &
           - props(17) * muC**2 / (muC + 1.0d0) - props(18) * muC**3 / (muC + 1.0d0)**2)**2
    else
      pH = rho0 * props(15)**2 * muC
    end if
  end subroutine mieGruneisen

  double precision function jcY(eqps)
    double precision, intent(in) :: eqps
    jcY = (props(4) + props(5) * max(eqps, 0.0d0)**props(7)) * &
          (1.0d0 + props(6) * log(rateStar)) * thetaFac
  end function jcY

  double precision function ddot6(a, b)
    double precision, intent(in) :: a(6), b(6)
    ddot6 = a(1)*b(1) + a(2)*b(2) + a(3)*b(3) + 2.0d0 * (a(4)*b(4) + a(5)*b(5) + a(6)*b(6))
  end function ddot6

  ! VUMAT defgrad order: F11 F22 F33 F12 F23 F31 F21 F32 F13
  double precision function det9(fv)
    double precision, intent(in) :: fv(9)
    det9 = fv(1) * (fv(2) * fv(3) - fv(5) * fv(8)) &
         - fv(4) * (fv(7) * fv(3) - fv(5) * fv(6)) &
         + fv(9) * (fv(7) * fv(8) - fv(2) * fv(6))
  end function det9

end subroutine vumat
