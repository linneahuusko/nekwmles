!> @brief Rough log law in implicit form
      subroutine wmles_set_momentum_flux(i)
      implicit none

      include 'SIZE'
      include 'TSTEP'
      include 'FRAMELP'
      include 'WMLES'

      ! sampling height
      real h

      ! obukhov length
      real l_obukhov, l_upper, l_lower, l_backup, l_old

      ! the indices of the gll point
      integer i, ix, iy, iz, ie, count

      ! sampled velocity
      real magvh

      ! richardson number
      real rib

      real utau, utau_old, g, th, ts, q

      ! newton iteration stuff
      real f, dfdl, fd_h

      ! log law parameters
      real kappa, z0, z1

      ! similarity law for velocity and heat
      real similarity_law, similarity_law_q

      ! dummy variables for retrieving parameters
      integer itmp
      logical ltmp
      character*20 ctmp
!-----------------------------------------------------------------------


      ! assign kappa and B and z0
      call rprm_rp_get(itmp,kappa,ltmp,ctmp,wmles_logkappa_id,rpar_real)
      call rprm_rp_get(itmp,z0,ltmp,ctmp,wmles_z0_id,rpar_real)
      call rprm_rp_get(itmp,z1,ltmp,ctmp,wmles_z1_id,rpar_real)

      g = 9.80665

      ix = wmles_indices(i, 1)
      iy = wmles_indices(i, 2)
      iz = wmles_indices(i, 3)
      ie = wmles_indices(i, 4)

      h = wmles_sampling_h(i)


      ! Sample the values at the sampling point
      ! Velocity
      magvh = wmles_solh(i, 1)**2 +
!     $        wmles_solh(i, 2)**2 + ***
     $        wmles_solh(i, 3)**2
      magvh = sqrt(magvh)

      ! Temperature
      th = wmles_solh(i, 4)

      ! ts =erature
      if (wmles_ifviscosity) then
        ts = wmles_solh(i, 5) !not actually supported yet!
      else
        ts = wmles_surface_temp
        ! if (i .eq. 1) then
        !   write(*,*) "surface temp", ts
        ! endif
      endif

      ! Get uncorrected utau for a first guess other wise from last
      ! timestep
      if (ISTEP .lt. 3) then
        utau = wmles_tau(i, 1)**2 +
!     $         wmles_tau(i, 2)**2 + ***
     $         wmles_tau(i, 3)**2
        utau = sqrt(sqrt(utau))
      else
        utau = magvh*kappa/log(h/z0)
      end if
      ! write(*,*) "utau", utau, magvh
      ! utau = magvh*kappa/log(h/z0)

      if (temperature_forcing) then
        q = kappa*utau*(ts - th)/log(h/z1)
        ! write(*,*) "heat flux", q, utau, ts, th
      else
        q = wmles_q(i)
      endif


      if (ISTEP .gt. 3) then
        if (temperature_forcing) then
          q = kappa*utau*(ts - th)/log(h/z1)
          rib = g*h/th*(th - ts)/magvh**2
          ! write(*,*) "Heat flux", q, utau, ts, th
        else
          q = wmles_q(i)
          rib = -g*h/th*q/(magvh**3*kappa**2)
        endif

        ! Obukhov l based on the previous-step utau
        l_obukhov = -(wmles_theta0*utau**3)/(kappa*g*q)
        wmles_lobukhov(i) = l_obukhov

        ! In case the iteration diverges we will just use this
        l_backup = l_obukhov

        l_old = 0
        count = 0
c        !write(*,*) "ERR",  abs(l_old - l_obukhov)/l_obukhov
        if (rib.le.0) then
          do while ((abs(l_old - l_obukhov)/abs(l_obukhov) .gt. 1e-3)
     $             .and. (count .lt. 20))

            l_old = l_obukhov
            count = count + 1

            ! for the central diff for evaluating dfdl
            fd_h = 1e-3*l_obukhov
            l_upper = l_obukhov + fd_h
            l_lower = l_obukhov - fd_h
            if (temperature_forcing) then
              f=(rib - h/l_obukhov*similarity_law_q(l_obukhov, h, z0)
     $          /similarity_law(l_obukhov, h, z0)**2)
    !           write(*,*) "rib =", rib, "l =", l_obukhov
    !           write(*,*) "f = ", f
    !           write(*,*) "sim_q =",similarity_law_q(l_obukhov, h, z0),
    !  $                "sim_u = ", similarity_law(l_obukhov, h, z0)
              dfdl = (-h/l_upper*similarity_law_q(l_upper, h, z0)
     $             /similarity_law(l_upper, h, z0)**2)
              ! write(*,*) "dfdl1 = ", dfdl
              dfdl=dfdl + (h/l_lower*similarity_law_q(l_lower, h, z0) ! I found a typo here, now it always converges but for very large l_obukhov !!!
     $             /similarity_law(l_lower, h, z0)**2)
              ! write(*,*) "dfdl2 = ", dfdl
              dfdl = dfdl/(2*fd_h)
              ! write(*,*) "dfdl3 = ", dfdl
            else
              f = (rib - h/l_obukhov/
     $        similarity_law(l_obukhov, h, z0)**3)

              dfdl = (-h/l_upper/similarity_law(l_upper, h, z0)**3)
              dfdl = dfdl + (h/l_lower/
     $        similarity_law(l_lower, h, z0)**3)
              dfdl = dfdl/(2*fd_h)
            endif

            l_obukhov = l_obukhov - f/dfdl

            ! write(*,*) l_backup, l_obukhov, count, rib
            ! write(*,*) f, dfdl, fd_h
            ! write(*,*) ""
            ! write(*,*) ""
            ! write(*,*) ""
            ! write(*,*) ts, th, q

            ! if (i.eq.1) then
            !   write(*,*) "l_obukhov = ", l_obukhov, count
            ! endif
            ! This is an adhoc upper bound for L, at which point we
            ! consider N-R to be diverged
            if (abs(l_obukhov) .gt. 20000 .or.
     $        abs(l_obukhov) .lt. 1e-5) then
              ! count = 20
              ! write(*,*) "Too large/small :(", l_obukhov
              ! write(*,*) "rib = ", rib, "utau =", utau
              ! write(*,*) "f =", f, "dfdl =", dfdl, "f/dfdl =", f/dfdl
            end if
          enddo
        else
          ! write(*,*) "Using fake l_obukhov"
          l_obukhov = -100
        endif


        ! if we did not converge
        if (count .eq. 20) then
          write(*,*) "Unconverged :("
          l_obukhov = l_backup
        endif

        wmles_lobukhov(i) = l_obukhov

        ! compute u* with the new obukhov length
        utau = kappa*magvh/similarity_law(l_obukhov, h, z0)

        if (temperature_forcing) then
          q = kappa*utau*(ts - th)/similarity_law_q(l_obukhov, h, z0)
        endif

      endif

      ! Assign tau proportional to the velocity magnitudes at
      ! the sampling point
      wmles_tau(i, 1) = -utau**2*wmles_solh(i, 1)/magvh
      wmles_tau(i, 2) = 0 !-utau**2*wmles_solh(i, 2)/magvh !***
      wmles_tau(i, 3) = -utau**2*wmles_solh(i, 3)/magvh
      wmles_q(i) = q
      end


!> @brief Compute correction for the u log law in the convective case
      real function correction(z, l)
      implicit none

      real z, l, xi, pi
!-----------------------------------------------------------------------

      pi = 4*atan(1.0)
      xi = (1.0 - 16.0*z/l)**0.25
      correction = 2*log(0.5*(1 + xi)) + log(0.5*(1 + xi**2)) -
     $             2*atan(xi) + pi/2
      ! write(*,*) "correction", correction
      end

!> @brief Compute correction for the q log law in the convective case
      real function correction_q(z, l)
      implicit none

      real z, l, xi, pi
!-----------------------------------------------------------------------

      pi = 4*atan(1.0)
      xi = (1.0 - 16.0*z/l)**0.25
      correction_q = 2*log(0.5*(1 + xi**2))
      ! write(*,*) "correction_q", correction_q
      end

!> @brief Compute the similarity law for velocity
      real function similarity_law(l_obukhov, h, z0)
      implicit none

      real l_obukhov, h, z0
      real correction
!-----------------------------------------------------------------------

      similarity_law = log(h/z0) - correction(h, l_obukhov)
     $                           + correction(z0, l_obukhov)

    !   write(*,*) "correction", correction(h, l_obukhov),
    !  $ correction(z0, l_obukhov)
      end

!> @brief Compute the similarity law for heat
      real function similarity_law_q(l_obukhov, h, z1)
      implicit none

      real l_obukhov, h, z1
      real correction_q
!-----------------------------------------------------------------------

      similarity_law_q = log(h/z1) - correction_q(h, l_obukhov)
     $                           + correction_q(z1, l_obukhov)

    !   write(*,*) "correction_q", correction_q(h, l_obukhov),
    !  $ correction_q(z1, l_obukhov)

      end
