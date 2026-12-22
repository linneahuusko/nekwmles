!> @brief Smooth log law for temperature
!> @author Linnea Huusko May 2023, based on rough_temperature by Timofey Mukha
      subroutine wmles_set_heat_flux(i)
      implicit none

      include 'SIZE'
      include 'FRAMELP'
      include 'WMLES'
      include 'INPUT'

      ! sampling height
      real h

      ! local sampled and surface temperature
      real th, ts

      ! the indices of the gll point
      integer i, ix, iy, iz, ie

      real u,uplus,y,yplus,utau

      ! log law parameters
      real kappa, C

      ! dummy variables for retrieving parameters
      integer itmp
      logical ltmp
      character*20 ctmp
!-----------------------------------------------------------------------

      ! assign kappa and C
      call rprm_rp_get(itmp,kappa,ltmp,ctmp,wmles_logkappa_id,rpar_real)
      ! call rprm_rp_get(itmp,logb,ltmp,ctmp,wmles_logb_id,rpar_real) ! modify this

      C = 0.1    ! temporary value until we make this a parameter
      ! (this value is the estimated y-intercept in figure 1a of
      ! Pirozzoli et al. 2016)

      h = wmles_sampling_h(i)

      ! Get utau (should be previously computed by set_momentum_flux)
      utau = wmles_tau(i, 1)**2 +
     $       wmles_tau(i, 2)**2 +
     $       wmles_tau(i, 3)**2
      utau = sqrt(sqrt(utau))

      uplus = u/utau
      yplus = y*utau/param(2)

      th = wmles_solh(i, 4)

      if (wmles_ifviscosity) then
        ts = wmles_solh(i, 5)
      else
        ts = wmles_surface_temp(i)
      endif

      wmles_q(i) = uplus*(ts - th)/(1/kappa * log(yplus) + C)

      end
