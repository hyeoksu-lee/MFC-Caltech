!>
!! @file
!! @brief Contains module m_projection

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief All-Mach pressure projection, Fuster and Popinet JCP (2018): advection by a persistent face velocity, then the face-based
!! pressure equation p - rho*c^2*tau^2*div(rho_f^-1 grad p) = p_adv - rho*c^2*tau*div(u*_f), solved by m_multigrid
module m_projection

    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_variables_conversion
    use m_boundary_common
    use m_eos
    use m_body_forces
    use m_riemann_state
    use m_projection_helpers
    use m_multigrid
    use m_multigrid_levels, only: mg_lev, f_seam_rank
    use m_nvtx
    use m_constants
    use m_bubbles, only: f_rddot, f_cpbw_KM

    implicit none

    private; public :: s_initialize_projection_module, s_projection_rhs, s_projection_face_props, s_projection_heat, &
        & s_projection_apply, s_projection_dt_begin, s_finalize_projection_module, s_cons_dirk_begin, s_cons_dirk_base, &
        & s_cons_dirk_stage, s_cons_dirk_restore, s_cons_dirk_accept, s_cons_keep_source, cons_rejected, bub_short, bub_guard, &
        & bub_dt_min

    real(wp), allocatable, dimension(:,:,:,:) :: u_face             !< face velocity; index j is the face between cells j and j+1
    real(wp), allocatable, dimension(:,:,:,:) :: u0_face            !< the face velocity that transported the current stage
    real(wp), allocatable, dimension(:,:,:)   :: divu_face, p_rate  !< div of u_face, and the pressure transport rate
    !> upwind pressure flux on the faces of one direction, then their acceleration in the correction
    real(wp), allocatable, dimension(:,:,:) :: face_flux
    real(wp), allocatable, dimension(:,:,:) :: p_stage, p_step0
    real(wp), allocatable, dimension(:,:,:) :: rhostar  !< star density with one ghost layer
    !> Right-hand side of the SPD pressure system. Its operator is assembled in the multigrid's finest level, mg_lev(1): the
    !! diagonal D_c in diag, and the face conductances A_f/(rho_f d_f) in cond_x, cond_y and cond_z, each cell holding its low faces
    real(wp), allocatable, dimension(:,:,:)          :: p_sys_rhs
    real(wp), allocatable, dimension(:,:,:)          :: p_guess   !< pressure-solve initial guess, then solution
    real(stp), allocatable, dimension(:,:,:), target :: p_solved  !< solved pressure, with ghosts for the halo
    type(scalar_field), dimension(1)                 :: p_solved_sf
    $:GPU_DECLARE(create='[p_solved_sf]')
    $:GPU_DECLARE(create='[u_face, u0_face, divu_face, p_rate, face_flux, p_stage, p_step0, rhostar, p_sys_rhs, p_guess]')
    $:GPU_DECLARE(create='[p_solved]')
    !> Well-balanced surface tension, set over one ghost layer: curvature (1) and |grad c| (2), both zero outside the interface band
    real(wp), allocatable, dimension(:,:,:,:) :: curv
    !> grad(alpha_1) (1:num_dims) and its magnitude (0), set over two ghost layers
    real(wp), allocatable, dimension(:,:,:,:) :: grad_alpha
    $:GPU_DECLARE(create='[curv, grad_alpha]')

    !> Boundary code of each domain face, low (1) and high (2) side, copied from bc_type: walls and boundary patches per face
    integer, allocatable, dimension(:,:,:) :: bc_face_x, bc_face_y, bc_face_z
    $:GPU_DECLARE(create='[bc_face_x, bc_face_y, bc_face_z]')
    !> proj_cons: reconstructed face states (L 1, R 2) of each direction, of the primitives fq_var
    real(wp), allocatable, dimension(:,:,:,:,:,:) :: fq
    !> proj_cons: face data of each direction (cf_* slots), the base state and cell scratch (cw_* slots)
    real(wp), allocatable, dimension(:,:,:,:,:) :: cf
    real(wp), allocatable, dimension(:,:,:,:)   :: qb, cw
    integer, allocatable, dimension(:)          :: fq_var
    integer                                     :: nfq, fq_p, fq_a, ncf, cf_ke, cf_u, cf_au, cf_pu, cf_hu, cf_pf, cf_uh, cf_wl
    integer                                     :: fq_c, cf_c, cf_w  !< colour function: face state, flux, and w for its div(w) term
    integer                                     :: cf_j  !< balanced-force CSF: capillary pressure jump sigma kappa_f (c_b - c_a)
    integer                                     :: cf_kd  !< proj_shock_diss: coefficient of the velocity jump in the face pressure
    !> Sub-grid bubbles: first slot of the bubble variables (n R, n V of each bin, then n) in fq and in cf, the slots of the face
    !! velocity of the stage base and of its excess over the average of the cell velocities, and of the void fraction and its flux
    integer :: fq_b, cf_b, cf_ub, cf_du, fq_v, cf_vu
    !> A cell holds phase A at the volume fraction a, sub-grid bubbles at the void fraction v and phase B in the rest. Two fluids: A
    !! and B are fluids 1 and 2, v = 0. With bubbles B is the liquid, fluid 1, and A the resolved gas, fluid 2 of 3 (the last slot
    !! is the void), or absent if num_fluids = 1. The bubbles' gas holds no energy. a_idx: alpha of A. For A and B: Gamma, Pi, the
    !! isentropic exponent and the stiffened-gas pi
    integer                :: a_idx
    integer, dimension(2)  :: mix_rho  !< partial densities of A and B
    real(wp), dimension(2) :: mix_gam, mix_pi, mix_g, mix_pik
    !> The face velocity is a state of its own (see s_cons_face_excess). It is less damped, and next to a resolved interface it
    !! rings
    logical                                     :: carry_uf
    real(wp), allocatable, dimension(:,:,:,:)   :: bub_r  !< bubble radii of the last iterate, where the next one starts
    real(wp), allocatable, dimension(:,:,:,:,:) :: dirk_uf  !< TR-BDF2 derivatives of the face velocity, slots as in dirk_f
    integer, parameter                          :: bub_max_iter = 60  !< most Newton iterations of one bubble's implicit step
    $:GPU_DECLARE(create='[fq_b, cf_b, cf_ub, cf_du, fq_v, cf_vu, a_idx, mix_gam, mix_pi, mix_g, mix_pik, mix_rho, bub_r, &
                  & dirk_uf, carry_uf]')
    !> Explicit sources of the stage (viscous and capillary-stress fluxes) for the momenta and total energy
    real(wp), allocatable, dimension(:,:,:,:) :: src
    real(wp)                                  :: p_floor    !< floor of p + pi_k in the phase isentropes and moduli
    real(wp), dimension(2)                    :: rho_floor  !< lowest densities the phase isentropes reach
    $:GPU_DECLARE(create='[fq, cf, qb, cw, fq_var, nfq, fq_p, fq_a, ncf, cf_ke, cf_u, cf_au, cf_pu, cf_hu, cf_pf, cf_uh, cf_wl]')
    $:GPU_DECLARE(create='[fq_c, cf_c, cf_w, cf_j, src]')
    $:GPU_DECLARE(create='[p_floor, rho_floor]')
    !> proj_shock_diss: one velocity component with ghosts (the search direction, then the solution), and its line solve's scratch
    real(stp), allocatable, dimension(:,:,:), target :: v_line
    type(scalar_field), dimension(1)                 :: v_line_sf
    real(wp), allocatable, dimension(:,:,:,:)        :: line
    logical, dimension(3)                            :: diss_on     !< some face of that direction dissipates in this stage
    integer                                          :: diss_reach  !< faces to each side whose pressure jumps set the strength
    integer, parameter                               :: ln_x = 1, ln_r = 2, ln_q = 3, ln_diag = 4
    integer, parameter                               :: diss_max_iter = 500
    $:GPU_DECLARE(create='[v_line, v_line_sf, line, cf_kd, diss_reach]')
    logical :: cons_rejected  !< the last proj_cons stage stopped early and its step needs a smaller dt (see s_cons_check)
    logical :: bub_short  !< rejected because a bubble collapses or rebounds too fast for a TR-BDF2 stage (bub_guard)
    logical :: bub_guard = .false.  !< the stage is one of TR-BDF2
    real(wp), parameter :: bub_dt_min = 1._wp/16._wp  !< split a step for that down to this fraction; then use backward Euler
    !> proj_cons TR-BDF2: y_n, the stage base and the stage derivatives (slot 1: F_1, which is F_3 of the step before; slot 2: F_2;
    !! slot 3: F_3, moved to slot 1 when the step is accepted)
    real(wp), allocatable, dimension(:,:,:,:)   :: dirk_y, dirk_b
    real(wp), allocatable, dimension(:,:,:,:,:) :: dirk_f
    logical                                     :: dirk_started
    $:GPU_DECLARE(create='[dirk_y, dirk_b, dirk_f]')
    !> Cell scratch: kinetic-energy transport, a of the base and new, base modulus, base pressure, capillary work rate, the void
    !! fraction v of the base and new, and with bubbles the pressure iterate of A and B (p_solved then holds the mixture pressure)
    !! and the compliance dv/dp
    integer, parameter :: cw_fked = 1, cw_anew = 2, cw_b = 3, cw_pbase = 4, cw_wcap = 5, cw_abase = 6, cw_vbase = 7, cw_vnew = 8, &
        & cw_pit = 9, cw_dvdp = 10
    !> Extrapolation (-3) faces with bc_[x,y,z]%pres_out set are pressure outlets: the solve couples them to a ghost at pres_out
    logical, dimension(3)  :: has_pres_out
    real(wp), dimension(3) :: pres_out
    logical, dimension(3)  :: seam_lo, seam_hi  !< that side couples to another rank or, periodically, to this one
    $:GPU_DECLARE(create='[has_pres_out, pres_out, seam_lo, seam_hi]')
    logical :: faces_ready       !< u_face has been seeded from the cell velocities
    logical :: well_balanced_st  !< well-balanced surface tension
    $:GPU_DECLARE(create='[well_balanced_st]')
    !> Loop bounds by direction d: face_bounds(:, d) spans the d faces (-1 to m, n, p along d); plane_bounds(:, d, plane_*) one
    !! plane normal to d (m_constants)
    type(int_bounds_info), dimension(3, 3)                                         :: face_bounds
    type(int_bounds_info), dimension(3, 3,proj_plane_ghost_lo:proj_plane_ghost_hi) :: plane_bounds
    !> The cells and g ghost layers (g = 1, 2) in each active direction: ghost_bounds(:, g)
    type(int_bounds_info), dimension(3, 2) :: ghost_bounds
    $:GPU_DECLARE(create='[face_bounds, plane_bounds, ghost_bounds]')

contains

    !> Allocates the projection's face and pressure arrays and sets its boundary data and loop bounds
    impure subroutine s_initialize_projection_module()

        integer :: n_ghost

        @:ALLOCATE(u_face(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end, 1:num_dims))
        @:ALLOCATE(u0_face(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end, 1:num_dims))
        @:ALLOCATE(divu_face(0:m, 0:n, 0:p), p_rate(0:m, 0:n, 0:p), p_stage(0:m, 0:n, 0:p), p_step0(0:m, 0:n, 0:p))
        @:ALLOCATE(face_flux(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end), &
                   & rhostar(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end))
        @:ALLOCATE(p_sys_rhs(0:m, 0:n, 0:p), p_guess(0:m, 0:n, 0:p))
        @:ALLOCATE(p_solved(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end))

        ! Zeroed so that copying u_face over the whole buffer (s_projection_apply) never moves unset values
        u_face = 0._wp
        $:GPU_UPDATE(device='[u_face]')

        p_solved_sf(1)%sf => p_solved  ! Alias to reuse existing buffer population routine
        $:GPU_ENTER_DATA(copyin='[p_solved_sf(1)%sf]')
        $:GPU_ENTER_DATA(attach='[p_solved_sf(1)%sf]')

        #:for NORM_DIR, XYZ in [(1, 'x'), (2, 'y'), (3, 'z')]
            seam_lo(${NORM_DIR}$) = f_seam_rank(bc_${XYZ}$%beg, num_dims >= ${NORM_DIR}$) >= 0
            seam_hi(${NORM_DIR}$) = f_seam_rank(bc_${XYZ}$%end, num_dims >= ${NORM_DIR}$) >= 0
            has_pres_out(${NORM_DIR}$) = .not. f_is_default(bc_${XYZ}$%pres_out) .and. num_dims >= ${NORM_DIR}$
            pres_out(${NORM_DIR}$) = merge(bc_${XYZ}$%pres_out, 0._wp, has_pres_out(${NORM_DIR}$))
        #:endfor
        $:GPU_UPDATE(device='[has_pres_out, pres_out, seam_lo, seam_hi, proj_woods_modulus]')
        call s_initialize_multigrid_module()

        @:ALLOCATE(bc_face_x(0:n, 0:p, 1:2), bc_face_y(0:merge(m, 0, n > 0), 0:p, 1:2), bc_face_z(0:merge(m, 0, p > 0), &
                   & 0:merge(n, 0, p > 0), 1:2))
        faces_ready = .false.
        do n_ghost = 1, 2
            ghost_bounds(:,n_ghost)%beg = 0
            ghost_bounds(1, n_ghost)%end = m
            ghost_bounds(2, n_ghost)%end = n
            ghost_bounds(3, n_ghost)%end = p
        end do
        #:for NORM_DIR, LAST in [(1, 'm'), (2, 'n'), (3, 'p')]
            if (num_dims >= ${NORM_DIR}$) then
                call s_proj_set_bounds(${NORM_DIR}$, -1, ${LAST}$, face_bounds(:,${NORM_DIR}$))
                call s_proj_set_bounds(${NORM_DIR}$, -1, -1, plane_bounds(:,${NORM_DIR}$, proj_plane_ghost_lo))
                call s_proj_set_bounds(${NORM_DIR}$, 0, 0, plane_bounds(:,${NORM_DIR}$, proj_plane_first))
                call s_proj_set_bounds(${NORM_DIR}$, ${LAST}$, ${LAST}$, plane_bounds(:,${NORM_DIR}$, proj_plane_last))
                call s_proj_set_bounds(${NORM_DIR}$, ${LAST}$ + 1, ${LAST}$ + 1, plane_bounds(:,${NORM_DIR}$, proj_plane_ghost_hi))
                do n_ghost = 1, 2
                    ghost_bounds(${NORM_DIR}$, n_ghost)%beg = -n_ghost
                    ghost_bounds(${NORM_DIR}$, n_ghost)%end = ${LAST}$ + n_ghost
                end do
            end if
        #:endfor
        $:GPU_UPDATE(device='[face_bounds, plane_bounds, ghost_bounds]')

        well_balanced_st = surface_tension .and. surface_tension_model == surface_tension_model_csf
        $:GPU_UPDATE(device='[well_balanced_st]')
        if (well_balanced_st) then
            @:ALLOCATE(curv(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end, 1:2))
            @:ALLOCATE(grad_alpha(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end, 0:3))
        else
            @:ALLOCATE(curv(0:0, 0:0, 0:0, 1:2), grad_alpha(0:0, 0:0, 0:0, 0:3))
        end if

        if (proj_cons) call s_cons_initialize()

        ! The adaptive step starts acoustic-limited, so it always ramps up to its advective size
        if (cfl_adap_dt .and. ramp_ratio <= 0._wp) ramp_ratio = proj_ramp_default

    end subroutine s_initialize_projection_module

    !> Before the cell loop of s_compute_dt: the sound-speed divisor (the acoustics are implicit, so only the flow limits dt, up to
    !! an optional cap of proj_max_acfl times the acoustic step; 0 drops the sound speed), whether this is the acoustic seeding
    !! step, and the body-force bound on the inviscid candidate
    impure subroutine s_projection_dt_begin(c_div, seeding, icfl_dt)

        real(wp), intent(out)   :: c_div
        real(wp), intent(inout) :: icfl_dt
        logical, intent(out)    :: seeding
        real(wp)                :: amax, hmin

        ! The first adaptive step of a fresh start is acoustic-limited: from rest nothing bounds the pressure-driven accelerations.
        ! A restart resumes at mytime > 0 and takes its first step from its state

        seeding = cfl_adap_dt .and. mytime <= 0._wp
        c_div = merge(1._wp, max(proj_max_acfl, 0._wp), seeding)

        ! A body force, not the sound speed, bounds dt for fluid starting from rest: a parcel accelerated from rest over one step
        ! then moves at most cfl_target**2/2 cells
        if (bodyForces) then
            amax = 0._wp
            #:for XYZ in ['x', 'y', 'z']
                if (bf_${XYZ}$) amax = amax + (abs(g_${XYZ}$) + abs(k_${XYZ}$))**2
            #:endfor
            hmin = minval(dx(0:m))
            if (n > 0) hmin = min(hmin, minval(dy(0:n)))
            if (p > 0) hmin = min(hmin, minval(dz(0:p)))
            if (amax > 0._wp) icfl_dt = min(icfl_dt, cfl_target*sqrt(hmin/sqrt(amax)))
        end if

    end subroutine s_projection_dt_begin

    !> Copy the boundary code of each domain face from bc_type, on the host where pre-process left it
    impure subroutine s_projection_face_codes(bc_type)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        integer                                                    :: side

        do side = 1, 2
            bc_face_x(:,:,side) = int(bc_type(1, side)%sf(0,:,:))
            if (num_dims > 1) bc_face_y(:,:,side) = int(bc_type(2, side)%sf(0:m,0,:))
            if (num_dims > 2) bc_face_z(:,:,side) = int(bc_type(3, side)%sf(0:m,0:n,0))
        end do
        $:GPU_UPDATE(device='[bc_face_x, bc_face_y, bc_face_z]')

    end subroutine s_projection_face_codes

    !> Face velocity from the average of the cell velocities either side (primitive velocities, with ghosts)
    subroutine s_projection_init_faces(q_prim_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer                                             :: mom_idx, j, k, l

        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            u_face(j, k, l, ${NORM_DIR}$) = 0.5_wp*(real(q_prim_vf(mom_idx)%sf(j, k, l), &
                                   & wp) + real(q_prim_vf(mom_idx)%sf(${SF(' + 1')}$), wp))
                            if (f_wall_face(f_face_bc(${NORM_DIR}$, j, k, l))) u_face(j, k, l, ${NORM_DIR}$) = 0._wp
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_init_faces

    !> A Dirichlet (-17) face carries the normal velocity of its ghost cell, which s_dirichlet sets from the boundary buffer and its
    !! inflow ramp
    subroutine s_dirichlet_faces(q_prim_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer                                             :: mom_idx, j, k, l

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                #:for S, IP, GHOST in [(1, 'proj_plane_ghost_lo', ''), (2, 'proj_plane_last', ' + 1')]
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                    do l = plane_bounds(3, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(3, ${NORM_DIR}$, ${IP}$)%end
                        do k = plane_bounds(2, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(2, ${NORM_DIR}$, ${IP}$)%end
                            do j = plane_bounds(1, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(1, ${NORM_DIR}$, ${IP}$)%end
                                if (bc_face_${XYZ}$(${BC_COORDS}$, ${S}$) == BC_DIRICHLET) then
                                    u_face(j, k, l, ${NORM_DIR}$) = real(q_prim_vf(mom_idx)%sf(${SF(GHOST)}$), wp)
                                end if
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                #:endfor
            end if
        #:endfor

    end subroutine s_dirichlet_faces

    !> Boundary code of the face between cell (j, k, l) and the next one in direction dir: negative on a physical boundary,
    !! non-negative inside the domain (0) and on rank seams (the neighboring rank)
    pure function f_face_bc(dir, j, k, l) result(code)

        $:GPU_ROUTINE(function_name='f_face_bc', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: dir, j, k, l
        integer             :: code

        code = 0
        select case (dir)
        case (1)
            if (j == -1) code = bc_face_x(k, l, 1)
            if (j == m) code = bc_face_x(k, l, 2)
        case (2)
            if (k == -1) code = bc_face_y(j, l, 1)
            if (k == n) code = bc_face_y(j, l, 2)
        case (3)
            if (l == -1) code = bc_face_z(j, k, 1)
            if (l == p) code = bc_face_z(j, k, 2)
        end select

    end function f_face_bc

    !> Advective RHS of one direction sweep, upwinded on the face velocity; energy is rebuilt from p after the pressure solve
    subroutine s_projection_rhs(id, qL_prim_rs_vf, qR_prim_rs_vf, q_prim_vf, rhs_vf, bc_type)

        integer, intent(in) :: id
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(in) :: qL_prim_rs_vf, qR_prim_rs_vf
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp) :: u_f, alpha_up, alpha_rho_up, mass_flux
        logical :: upwind_l
        integer :: i, j, k, l

        if (id == 1) then
            if (.not. faces_ready) then
                call s_projection_face_codes(bc_type)
                call s_projection_init_faces(q_prim_vf)
                faces_ready = .true.
            end if
            $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        divu_face(j, k, l) = f_div_u_face(j, k, l)
                        p_stage(j, k, l) = real(q_prim_vf(eqn_idx%E)%sf(j, k, l), wp)
                        ! Transport sources q*div(u), which make alpha and p advect rather than compress
                        p_rate(j, k, l) = p_stage(j, k, l)*divu_face(j, k, l)
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, sys_size
                            rhs_vf(i)%sf(j, k, l) = 0._stp
                        end do
                        if (.not. proj_cons) then
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = eqn_idx%adv%beg, eqn_idx%adv%end
                                rhs_vf(i)%sf(j, k, l) = real(real(q_prim_vf(i)%sf(j, k, l), wp)*divu_face(j, k, l), stp)
                            end do
                        end if
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            call s_dirichlet_faces(q_prim_vf)
        end if

        ! The conservative stage forms every flux itself, from these face states
        if (proj_cons) then
            call s_cons_store_faces(id, qL_prim_rs_vf, qR_prim_rs_vf, q_prim_vf)
            if (id == 1 .and. well_balanced_st) call s_cons_capillary_jumps(q_prim_vf)
            return
        end if

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (id == ${NORM_DIR}$) then
                ! Face fluxes. Left state of a face is the right edge of the cell before it, right state the left edge of the next
                $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, u_f, alpha_up, alpha_rho_up, mass_flux, upwind_l]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            u_f = u_face(j, k, l, ${NORM_DIR}$)
                            upwind_l = u_f >= 0._wp
                            mass_flux = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_fluids
                                ! Upwind the partial densities directly: alpha_rho/alpha is a ratio of round-off where a phase
                                ! vanishes, and injects mass
                                if (upwind_l) then
                                    alpha_up = qL_prim_rs_vf(j, k, l, eqn_idx%adv%beg + i - 1)
                                    alpha_rho_up = qL_prim_rs_vf(j, k, l, i)
                                else
                                    alpha_up = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%adv%beg + i - 1)
                                    alpha_rho_up = qR_prim_rs_vf(${SF(' + 1')}$, i)
                                end if
                                flux_rs_vf(j, k, l, eqn_idx%adv%beg + i - 1) = alpha_up*u_f
                                flux_rs_vf(j, k, l, i) = alpha_rho_up*u_f
                                mass_flux = mass_flux + alpha_rho_up*u_f
                            end do
                            ! Momentum rides on the summed mass flux, so mass and momentum move with one operator
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_dims
                                if (upwind_l) then
                                    flux_rs_vf(j, k, l, eqn_idx%mom%beg + i - 1) = mass_flux*qL_prim_rs_vf(j, k, l, &
                                               & eqn_idx%mom%beg + i - 1)
                                else
                                    flux_rs_vf(j, k, l, eqn_idx%mom%beg + i - 1) = mass_flux*qR_prim_rs_vf(${SF(' + 1')}$, &
                                               & eqn_idx%mom%beg + i - 1)
                                end if
                            end do
                            if (upwind_l) then
                                face_flux(j, k, l) = u_f*qL_prim_rs_vf(j, k, l, eqn_idx%E)
                            else
                                face_flux(j, k, l) = u_f*qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E)
                            end if
                            ! The color function is not reconstructed; upwind its cell value
                            if (surface_tension) then
                                if (upwind_l) then
                                    flux_rs_vf(j, k, l, eqn_idx%c) = u_f*real(q_prim_vf(eqn_idx%c)%sf(j, k, l), wp)
                                else
                                    flux_rs_vf(j, k, l, eqn_idx%c) = u_f*real(q_prim_vf(eqn_idx%c)%sf(${SF(' + 1')}$), wp)
                                end if
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]')
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, sys_size
                                ! Energy is rebuilt from the solved pressure, not transported
                                if (i /= eqn_idx%E .and. .not. (model_eqns == model_eqns_6eq .and. i >= eqn_idx%int_en%beg &
                                    & .and. i <= eqn_idx%int_en%end)) then
                                    rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) + real((flux_rs_vf(${SF(' - 1')}$, &
                                           & i) - flux_rs_vf(j, k, l, i))/d${XYZ}$(${SV}$), stp)
                                end if
                            end do
                            p_rate(j, k, l) = p_rate(j, k, l) + (face_flux(${SF(' - 1')}$) - face_flux(j, k, l))/d${XYZ}$(${SV}$)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_rhs

    !> Face data that the viscous and capillary source fluxes otherwise take from a Riemann solve: interface Reynolds numbers, the
    !! mean face velocity, and for surface tension the face velocity whose divergence makes the color function advect
    subroutine s_projection_face_props(id, qL_prim_rs_vf, qR_prim_rs_vf)

        integer, intent(in)                                                                 :: id
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(in) :: qL_prim_rs_vf, qR_prim_rs_vf

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3) :: alpha_L, alpha_R
        #:else
            real(wp), dimension(num_fluids) :: alpha_L, alpha_R
        #:endif
        real(wp), dimension(2) :: Re_L, Re_R
        integer                :: i, j, k, l

        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (id == ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, alpha_L, alpha_R, Re_L, Re_R]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            if (viscous) then
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, num_fluids
                                    alpha_L(i) = qL_prim_rs_vf(j, k, l, eqn_idx%adv%beg + i - 1)
                                    alpha_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%adv%beg + i - 1)
                                end do
                                call s_compute_interface_reynolds(alpha_L, Re_L)
                                call s_compute_interface_reynolds(alpha_R, Re_R)
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, 2
                                    Re_avg_rs_vf(j, k, l, i) = 2._wp/(1._wp/Re_L(i) + 1._wp/Re_R(i))
                                end do
                            end if
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_vels
                                vel_src_rs_vf(j, k, l, i) = 0.5_wp*(qL_prim_rs_vf(j, k, l, &
                                              & eqn_idx%mom%beg + i - 1) + qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%mom%beg + i - 1))
                            end do
                            if (surface_tension) flux_src_rs_vf(j, k, l, eqn_idx%adv%beg) = u_face(j, k, l, ${NORM_DIR}$)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_face_props

    !> Conduction heating of one sweep: p_rate gains -div(flux_src_rs_vf(E))/Gamma, since d(rho e) = Gamma dp at fixed alpha and
    !! densities
    subroutine s_projection_heat(id, q_prim_vf)

        integer, intent(in)                                 :: id
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        real(wp)                                            :: rho, gamma, pi_inf, qv

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3) :: alpha_rho, alpha
        #:else
            real(wp), dimension(num_fluids) :: alpha_rho, alpha
        #:endif
        integer :: j, k, l

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (id == ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, rho, gamma, pi_inf, qv, alpha_rho, alpha]')
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            call s_compute_species_fraction(q_prim_vf, j, k, l, alpha_rho, alpha)
                            call s_compute_mixture_coefficients(alpha_rho, alpha, rho, gamma, pi_inf, qv)
                            p_rate(j, k, l) = p_rate(j, k, l) + (flux_src_rs_vf(${SF(' - 1')}$, eqn_idx%E) - flux_src_rs_vf(j, k, &
                                   & l, eqn_idx%E))/(d${XYZ}$(${SV}$)*gamma)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_heat

    !> Divergence of the face velocity in cell (j, k, l): the one operator the transport sources and the pressure equation share
    pure function f_div_u_face(j, k, l) result(div_u)

        $:GPU_ROUTINE(function_name='f_div_u_face', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: j, k, l
        real(wp)            :: div_u

        div_u = (u_face(j, k, l, 1) - u_face(j - 1, k, l, 1))/dx(j)
        if (num_dims > 1) div_u = div_u + (u_face(j, k, l, 2) - u_face(j, k - 1, l, 2))/dy(k)
        if (num_dims > 2) div_u = div_u + (u_face(j, k, l, 3) - u_face(j, k, l - 1, 3))/dz(l)

    end function f_div_u_face

    !> Six-equation mixture modulus of a cell at pressure pres
    function f_six_eqn_modulus(alpha_rho, alpha, pres) result(kmix)

        $:GPU_ROUTINE(function_name='f_six_eqn_modulus', parallelism='[seq]', cray_inline=True)

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3), intent(in) :: alpha_rho, alpha
        #:else
            real(wp), dimension(num_fluids), intent(in) :: alpha_rho, alpha
        #:endif
        real(wp), intent(in) :: pres
        real(wp)             :: kmix, kk, a, r
        integer              :: i

        kmix = 0._wp
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_fluids
            a = alpha(i); r = alpha_rho(i)
            call s_phase_bulk_modulus(pres, a, r, i, kk)
            if (proj_woods_modulus) then
                kmix = kmix + max(a, 0._wp)/max(kk, sgm_eps)
            else
                kmix = kmix + max(a, 0._wp)*kk
            end if
        end do
        if (proj_woods_modulus) kmix = 1._wp/max(kmix, sgm_eps)
        kmix = max(kmix, sgm_eps)

    end function f_six_eqn_modulus

    !> Capillary acceleration of the face between cells (j, k, l) and (j2, k2, l2), their centres dist apart
    pure function f_face_capillary(j, k, l, j2, k2, l2, dist, q_cons_vf) result(acc)

        $:GPU_ROUTINE(function_name='f_face_capillary', parallelism='[seq]', cray_inline=True)

        integer, intent(in)                                 :: j, k, l, j2, k2, l2
        real(wp), intent(in)                                :: dist
        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp)                                            :: acc

        acc = f_capillary_accel(curv(j, k, l, 1), curv(j2, k2, l2, 1), curv(j, k, l, 2), curv(j2, k2, l2, 2), &
                                & real(q_cons_vf(eqn_idx%adv%beg)%sf(j, k, l), wp), real(q_cons_vf(eqn_idx%adv%beg)%sf(j2, k2, &
                                & l2), wp), rhostar(j, k, l), rhostar(j2, k2, l2), dist)

    end function f_face_capillary

    !> Interface normal component d at cell (j, k, l), from grad_alpha
    pure function f_interface_normal(d, j, k, l) result(n_d)

        $:GPU_ROUTINE(function_name='f_interface_normal', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: d, j, k, l
        real(wp)            :: n_d

        n_d = f_normal(grad_alpha(j, k, l, d), grad_alpha(j, k, l, 0))

    end function f_interface_normal

    !> Curvature kappa = -div(n) in the interface band, with n = grad(alpha_1)/|grad(alpha_1)|.
    subroutine s_compute_curvature(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp)                                            :: curv_c
        integer                                             :: j, k, l, adv_idx

        adv_idx = eqn_idx%adv%beg
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = ghost_bounds(3, 2)%beg, ghost_bounds(3, 2)%end
            do k = ghost_bounds(2, 2)%beg, ghost_bounds(2, 2)%end
                do j = ghost_bounds(1, 2)%beg, ghost_bounds(1, 2)%end
                    grad_alpha(j, k, l, 1) = real(q_cons_vf(adv_idx)%sf(j + 1, k, l) - q_cons_vf(adv_idx)%sf(j - 1, k, l), &
                               & wp)/(x_cc(j + 1) - x_cc(j - 1))
                    grad_alpha(j, k, l, 2) = 0._wp
                    grad_alpha(j, k, l, 3) = 0._wp
                    if (num_dims > 1) grad_alpha(j, k, l, 2) = real(q_cons_vf(adv_idx)%sf(j, k + 1, l) - q_cons_vf(adv_idx)%sf(j, &
                        & k - 1, l), wp)/(y_cc(k + 1) - y_cc(k - 1))
                    if (num_dims > 2) grad_alpha(j, k, l, 3) = real(q_cons_vf(adv_idx)%sf(j, k, l + 1) - q_cons_vf(adv_idx)%sf(j, &
                        & k, l - 1), wp)/(z_cc(l + 1) - z_cc(l - 1))
                    grad_alpha(j, k, l, 0) = sqrt(grad_alpha(j, k, l, 1)**2 + grad_alpha(j, k, l, 2)**2 + grad_alpha(j, k, l, 3)**2)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, curv_c]')
        do l = ghost_bounds(3, 1)%beg, ghost_bounds(3, 1)%end
            do k = ghost_bounds(2, 1)%beg, ghost_bounds(2, 1)%end
                do j = ghost_bounds(1, 1)%beg, ghost_bounds(1, 1)%end
                    curv(j, k, l, 1) = 0._wp
                    curv(j, k, l, 2) = 0._wp
                    if (grad_alpha(j, k, l, 0) > capillary_cutoff) then
                        curv_c = -(f_interface_normal(1, j + 1, k, l) - f_interface_normal(1, j - 1, k, &
                                   & l))/(x_cc(j + 1) - x_cc(j - 1))
                        if (num_dims > 1) curv_c = curv_c - (f_interface_normal(2, j, k + 1, l) - f_interface_normal(2, j, k - 1, &
                            & l))/(y_cc(k + 1) - y_cc(k - 1))
                        if (num_dims > 2) curv_c = curv_c - (f_interface_normal(3, j, k, l + 1) - f_interface_normal(3, j, k, &
                            & l - 1))/(z_cc(l + 1) - z_cc(l - 1))
                        curv(j, k, l, 1) = curv_c
                        curv(j, k, l, 2) = grad_alpha(j, k, l, 0)
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_compute_curvature

    !> Pressure solve and correction on the blended (star) state of one RK stage
    impure subroutine s_projection_apply(q_cons_vf, bc_type, pb_in, mv_in, q_T_sf, rkc, stage)

        type(scalar_field), dimension(sys_size), intent(inout)                                     :: q_cons_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in)                                 :: bc_type
        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in
        type(scalar_field), intent(inout)                                                          :: q_T_sf
        real(wp), dimension(4), intent(in)                                                         :: rkc
        integer, intent(in)                                                                        :: stage
        real(wp)                                                                                   :: tau
        real(wp), dimension(3)                                                                     :: accel

        tau = rkc(3)*dt/rkc(4)

        call s_populate_variables_buffers(bc_type, q_cons_vf, pb_in, mv_in, q_T_sf)
        accel = 0._wp
        if (bodyForces) then
            call s_compute_acceleration(t_rhs)
            #:for D, XYZ in [(1, 'x'), (2, 'y'), (3, 'z')]
                if (bf_${XYZ}$) accel(${D}$) = accel_bf(${D}$)
            #:endfor
        end if

        call s_face_predictor(q_cons_vf, tau, accel)
        call s_assemble_pressure_system(q_cons_vf, tau, rkc, stage)

        if (stage == 1) then
            proj_pcg_iters = 0
            proj_pcg_res = 0._wp
        end if
        call nvtxStartRange("PROJ-PCG")
        call s_pressure_solve(bc_type)
        call nvtxEndRange

        ! Momentum moves before the correction so both sides of a rank seam upwind the same state
        if (proj_lag_corr == 2) call s_mass_lag(q_cons_vf, tau, .true.)
        call s_correct_faces(q_cons_vf, tau, accel)
        if (proj_lag_corr > 0) call s_mass_lag(q_cons_vf, tau, .false.)
        call s_rebuild_energy(q_cons_vf, tau)

    end subroutine s_projection_apply

    !> Star density and the face predictor u_face from the star cell velocities, keeping the transport velocity in u0_face
    subroutine s_face_predictor(q_cons_vf, tau, accel)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp), intent(in)                                :: tau
        real(wp), dimension(3), intent(in)                  :: accel
        real(wp)                                            :: dvel_bf
        integer                                             :: i, j, k, l, mom_idx, bc_code

        ! Keep the face velocity this stage was transported with, for s_mass_lag

        if (proj_lag_corr > 0) then
            $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
            do i = 1, num_dims
                do l = idwbuff(3)%beg, idwbuff(3)%end
                    do k = idwbuff(2)%beg, idwbuff(2)%end
                        do j = idwbuff(1)%beg, idwbuff(1)%end
                            u0_face(j, k, l, i) = u_face(j, k, l, i)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

        ! Star density with its ghosts, and the face predictor from the star cell velocities
        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]')
        do l = idwbuff(3)%beg, idwbuff(3)%end
            do k = idwbuff(2)%beg, idwbuff(2)%end
                do j = idwbuff(1)%beg, idwbuff(1)%end
                    rhostar(j, k, l) = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, num_fluids
                        rhostar(j, k, l) = rhostar(j, k, l) + real(q_cons_vf(i)%sf(j, k, l), wp)
                    end do
                    rhostar(j, k, l) = max(rhostar(j, k, l), sgm_eps)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        if (well_balanced_st) call s_compute_curvature(q_cons_vf)

        ! Body forces and well-balanced surface tension enter on faces, where they meet the pressure gradient that balances them.
        ! A Dirichlet face keeps its prescribed velocity and the normal velocity vanishes on walls
        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS, LAST in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l', 'm'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l', 'n'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k', 'p')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                dvel_bf = tau*accel(${NORM_DIR}$)
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, bc_code]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            bc_code = f_face_bc(${NORM_DIR}$, j, k, l)
                            if (f_wall_face(bc_code)) then
                                u_face(j, k, l, ${NORM_DIR}$) = 0._wp
                            else if (bc_code /= BC_DIRICHLET) then
                                u_face(j, k, l, ${NORM_DIR}$) = 0.5_wp*(real(q_cons_vf(mom_idx)%sf(j, k, l), wp)/rhostar(j, k, &
                                       & l) + real(q_cons_vf(mom_idx)%sf(${SF(' + 1')}$), wp)/rhostar(${SF(' + 1')}$)) + dvel_bf
                                if (well_balanced_st) u_face(j, k, l, ${NORM_DIR}$) = u_face(j, k, l, &
                                    & ${NORM_DIR}$) + tau*f_face_capillary(j, k, l, ${SF(' + 1')}$, &
                                    & 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), q_cons_vf)
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_face_predictor

    !> Diagonal (in mg_lev(1)%diag), right-hand side p_sys_rhs and initial guess p_guess of the stage's pressure system
    subroutine s_assemble_pressure_system(q_cons_vf, tau, rkc, stage)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp), intent(in)                                :: tau
        real(wp), dimension(4), intent(in)                  :: rkc
        integer, intent(in)                                 :: stage
        real(wp)                                            :: rho, gamma, pi_inf, qv, rho_c2, div_u, vol, ps

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3) :: alpha_rho, alpha
        #:else
            real(wp), dimension(num_fluids) :: alpha_rho, alpha
        #:endif
        integer :: j, k, l

        ! SPD system D_c p + sum_f K_f (p - p_nb) = b, the Helmholtz row scaled by V_c/(rho c^2 tau^2)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, rho, gamma, pi_inf, qv, rho_c2, div_u, vol, alpha_rho, alpha, ps]', &
                            & copyin='[rkc]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    if (stage == 1) p_step0(j, k, l) = p_stage(j, k, l)
                    call s_compute_species_fraction(q_cons_vf, j, k, l, alpha_rho, alpha)
                    call s_compute_mixture_coefficients(alpha_rho, alpha, rho, gamma, pi_inf, qv)
                    if (model_eqns == model_eqns_6eq) then
                        ps = p_stage(j, k, l)
                        rho_c2 = f_six_eqn_modulus(alpha_rho, alpha, ps)
                    else
                        rho_c2 = max(f_bulk_modulus(p_stage(j, k, l), gamma, pi_inf), sgm_eps)
                    end if
                    div_u = f_div_u_face(j, k, l)
                    vol = dx(j)
                    if (num_dims > 1) vol = vol*dy(k)
                    if (num_dims > 2) vol = vol*dz(l)
                    mg_lev(1)%diag(j, k, l) = vol/(rho_c2*tau*tau)
                    p_sys_rhs(j, k, l) = mg_lev(1)%diag(j, k, l)*((rkc(1)*p_stage(j, k, l) + rkc(2)*p_step0(j, k, &
                              & l) + rkc(3)*dt*p_rate(j, k, l))/rkc(4) - rho_c2*tau*div_u)
                    p_guess(j, k, l) = p_stage(j, k, l)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_assemble_pressure_system

    !> Correct u_face and the cell momenta by the solved pressure
    subroutine s_correct_faces(q_cons_vf, tau, accel)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(in)                                   :: tau
        real(wp), dimension(3), intent(in)                     :: accel
        real(wp)                                               :: dvel_bf, dvel_p
        integer                                                :: j, k, l, mom_idx, bc_code

        ! Face correction with the operator's own conductance (area 1), so div(u_face) matches the solved pressure exactly. Cells
        ! take the mean of their faces' net acceleration (body force less pressure gradient, zero on walls): a hydrostatic balance
        ! on the faces then leaves the cells at rest too, and for uniform density this is the centered pressure gradient

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS, LAST in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l', 'm'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l', 'n'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k', 'p')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                dvel_bf = tau*accel(${NORM_DIR}$)
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, dvel_p, bc_code]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            dvel_p = f_face_dvel_p(rhostar(j, k, l), rhostar(${SF(' + 1')}$), &
                                                   & 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), real(p_solved(j, k, l), &
                                                   & wp), real(p_solved(${SF(' + 1')}$), wp), tau)
                            u_face(j, k, l, ${NORM_DIR}$) = u_face(j, k, l, ${NORM_DIR}$) - dvel_p
                            face_flux(j, k, l) = dvel_bf - dvel_p
                            if (well_balanced_st) face_flux(j, k, l) = face_flux(j, k, l) + tau*f_face_capillary(j, k, l, &
                                & ${SF(' + 1')}$, 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), q_cons_vf)
                            bc_code = f_face_bc(${NORM_DIR}$, j, k, l)
                            if (f_wall_face(bc_code)) u_face(j, k, l, ${NORM_DIR}$) = 0._wp
                            if (f_wall_face(bc_code) .or. bc_code == BC_DIRICHLET) face_flux(j, k, l) = 0._wp
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            q_cons_vf(mom_idx)%sf(j, k, l) = real(real(q_cons_vf(mom_idx)%sf(j, k, l), wp) + rhostar(j, k, &
                                      & l)*0.5_wp*(face_flux(${SF(' - 1')}$) + face_flux(j, k, l)), stp)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_correct_faces

    !> Total energy from the solved pressure and the corrected state
    subroutine s_rebuild_energy(q_cons_vf, tau)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(in)                                   :: tau
        real(wp)                                               :: rho, gamma, pi_inf, qv, dyn_pres
        real(wp)                                               :: ps, kmix, k_ph, tdiv, p_ph, e_ph, e_tot, a1, r1

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3) :: alpha_rho, alpha
        #:else
            real(wp), dimension(num_fluids) :: alpha_rho, alpha
        #:endif
        integer :: i, j, k, l

        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, rho, gamma, pi_inf, qv, dyn_pres, alpha_rho, alpha, ps, kmix, k_ph, &
                            & tdiv, p_ph, e_ph, e_tot, a1, r1]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    call s_compute_species_fraction(q_cons_vf, j, k, l, alpha_rho, alpha)
                    call s_compute_mixture_coefficients(alpha_rho, alpha, rho, gamma, pi_inf, qv)
                    dyn_pres = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        dyn_pres = dyn_pres + 0.5_wp*real(q_cons_vf(i)%sf(j, k, l), wp)*(real(q_cons_vf(i)%sf(j, k, l), wp)/rho)
                    end do
                    if (model_eqns == model_eqns_6eq) then
                        ps = p_stage(j, k, l)
                        kmix = f_six_eqn_modulus(alpha_rho, alpha, ps)
                        tdiv = tau*f_div_u_face(j, k, l)
                        e_tot = dyn_pres
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, num_fluids
                            a1 = alpha(i); r1 = alpha_rho(i)
                            call s_phase_bulk_modulus(ps, a1, r1, i, k_ph)
                            p_ph = real(p_solved(j, k, l), wp) + (kmix - k_ph)*tdiv
                            call s_phase_internal_energy(p_ph, a1, r1, i, e_ph)
                            q_cons_vf(eqn_idx%int_en%beg + i - 1)%sf(j, k, l) = real(e_ph, stp)
                            e_tot = e_tot + e_ph
                        end do
                        q_cons_vf(eqn_idx%E)%sf(j, k, l) = real(e_tot, stp)
                    else
                        q_cons_vf(eqn_idx%E)%sf(j, k, l) = real(gamma*real(p_solved(j, k, l), wp) + pi_inf + qv + dyn_pres, stp)
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_rebuild_energy

    !> Move the densities and alpha, or the momentum (mom), by the correction u_face - u0_face; uses p_rate as scratch
    subroutine s_mass_lag(q_cons_vf, tau, mom)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(in)                                   :: tau
        logical, intent(in)                                    :: mom
        real(wp)                                               :: lag_div_q, lag_div_u, du_face, u_f
        integer                                                :: lag_var, q_idx, j, k, l, n_alpha, var_beg, var_end

        ! A lone fluid's alpha is 1, which the difference leaves unchanged

        n_alpha = merge(0, num_fluids, num_fluids == 1)
        var_beg = merge(num_fluids + n_alpha + 1, 1, mom)
        var_end = merge(num_fluids + n_alpha + num_dims, num_fluids + n_alpha, mom)
        do lag_var = var_beg, var_end
            if (lag_var <= num_fluids) then
                q_idx = lag_var
            else if (lag_var <= num_fluids + n_alpha) then
                q_idx = eqn_idx%adv%beg + lag_var - num_fluids - 1
            else
                q_idx = eqn_idx%mom%beg + lag_var - num_fluids - n_alpha - 1
            end if
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, lag_div_q, lag_div_u, du_face, u_f]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        lag_div_q = 0._wp
                        lag_div_u = 0._wp
                        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS, LAST in &
                                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l', 'm'), &
                                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l', 'n'), &
                                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k', 'p')]
                            #:set SV = STENCIL_VAR
                            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
                            if (num_dims >= ${NORM_DIR}$) then
                                ! High face: between this cell and the next
                                u_f = u_face(j, k, l, ${NORM_DIR}$)
                                ! The correction
                                if (mom) u_f = u_f - f_face_dvel_p(rhostar(j, k, l), rhostar(${SF(' + 1')}$), &
                                    & 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), real(p_solved(j, k, l), wp), &
                                    & real(p_solved(${SF(' + 1')}$), wp), tau)
                                if (f_wall_face(f_face_bc(${NORM_DIR}$, j, k, l))) u_f = 0._wp
                                du_face = u_f - u0_face(j, k, l, ${NORM_DIR}$)
                                lag_div_q = lag_div_q + du_face*real(merge(q_cons_vf(q_idx)%sf(j, k, l), &
                                                                     & q_cons_vf(q_idx)%sf(${SF(' + 1')}$), u_f >= 0._wp), &
                                                                     & wp)/d${XYZ}$(${SV}$)
                                lag_div_u = lag_div_u + du_face/d${XYZ}$(${SV}$)
                                ! Low face: between the previous cell and this one
                                u_f = u_face(${SF(' - 1')}$, ${NORM_DIR}$)
                                if (mom) u_f = u_f - f_face_dvel_p(rhostar(${SF(' - 1')}$), rhostar(j, k, l), &
                                    & 0.5_wp*(d${XYZ}$(${SV}$ - 1) + d${XYZ}$(${SV}$)), real(p_solved(${SF(' - 1')}$), wp), &
                                    & real(p_solved(j, k, l), wp), tau)
                                if (f_wall_face(f_face_bc(${NORM_DIR}$, ${SF(' - 1')}$))) u_f = 0._wp
                                du_face = u_f - u0_face(${SF(' - 1')}$, ${NORM_DIR}$)
                                lag_div_q = lag_div_q - du_face*real(merge(q_cons_vf(q_idx)%sf(${SF(' - 1')}$), &
                                                                     & q_cons_vf(q_idx)%sf(j, k, l), u_f >= 0._wp), &
                                                                     & wp)/d${XYZ}$(${SV}$)
                                lag_div_u = lag_div_u - du_face/d${XYZ}$(${SV}$)
                            end if
                        #:endfor
                        if (lag_var > num_fluids .and. lag_var <= num_fluids + n_alpha) lag_div_q = lag_div_q &
                            & - real(q_cons_vf(q_idx)%sf(j, k, l), wp)*lag_div_u
                        p_rate(j, k, l) = lag_div_q
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        q_cons_vf(q_idx)%sf(j, k, l) = real(real(q_cons_vf(q_idx)%sf(j, k, l), wp) - tau*p_rate(j, k, l), stp)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do

    end subroutine s_mass_lag

    !> Face conductances of the pressure operator, with the operator's own face density (f_cond). A boundary face carries one only
    !! where it couples to something: a rank or periodic seam, or a pressure outlet's ghost at pres_out; elsewhere it is a wall
    subroutine s_projection_conductances()

        integer  :: j, k, l
        real(wp) :: area
        logical  :: coupled

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS, LAST in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l', 'm'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l', 'n'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k', 'p')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, area, coupled]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            coupled = .true.
                            if (${SV}$ == -1) coupled = seam_lo(${NORM_DIR}$) .or. (has_pres_out(${NORM_DIR}$) &
                                & .and. bc_face_${XYZ}$(${BC_COORDS}$, 1) == BC_GHOST_EXTRAP)
                            if (${SV}$ == ${LAST}$) coupled = seam_hi(${NORM_DIR}$) .or. (has_pres_out(${NORM_DIR}$) &
                                & .and. bc_face_${XYZ}$(${BC_COORDS}$, 2) == BC_GHOST_EXTRAP)
                            ! The face between this cell and the next is the next cell's low face
                            mg_lev(1)%cond_${XYZ}$(${SF(' + 1')}$) = 0._wp
                            if (coupled) then
                                #:if NORM_DIR == 1
                                    area = 1._wp
                                    if (num_dims > 1) area = dy(k)
                                    if (num_dims > 2) area = area*dz(l)
                                #:elif NORM_DIR == 2
                                    area = dx(j)
                                    if (num_dims > 2) area = area*dz(l)
                                #:else
                                    area = dx(j)*dy(k)
                                #:endif
                                mg_lev(1)%cond_${XYZ}$(${SF(' + 1')}$) = f_cond(rhostar(j, k, l), rhostar(${SF(' + 1')}$), area, &
                                       & 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)))
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_conductances

    !> Solve the pressure system for p_solved, with filled ghosts, from the initial guess in p_guess
    impure subroutine s_pressure_solve(bc_type)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp)                                                   :: res
        integer                                                    :: iters, j, k, l

        call nvtxStartRange("PROJ-MG-BUILD")
        call s_projection_conductances()
        call s_mg_set_operator()
        call nvtxEndRange
        if (any(has_pres_out)) call s_pout_rhs()
        call s_mg_solve(p_sys_rhs, p_guess, iters, res)
        proj_pcg_iters = proj_pcg_iters + iters
        proj_pcg_res = max(proj_pcg_res, res)

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    p_solved(j, k, l) = real(p_guess(j, k, l), stp)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        call s_populate_scalar_buffers(bc_type, p_solved_sf)
        if (any(has_pres_out)) call s_pout_ghosts()

    end subroutine s_pressure_solve

    !> A pressure outlet's fixed ghost enters the right-hand side as its face's conductance times pres_out
    subroutine s_pout_rhs()

        integer :: j, k, l

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (has_pres_out(${NORM_DIR}$)) then
                #:for S, IP, FACE in [(1, 'proj_plane_first', ''), (2, 'proj_plane_last', ' + 1')]
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                    do l = plane_bounds(3, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(3, ${NORM_DIR}$, ${IP}$)%end
                        do k = plane_bounds(2, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(2, ${NORM_DIR}$, ${IP}$)%end
                            do j = plane_bounds(1, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(1, ${NORM_DIR}$, ${IP}$)%end
                                if (bc_face_${XYZ}$(${BC_COORDS}$, ${S}$) == BC_GHOST_EXTRAP) then
                                    p_sys_rhs(j, k, l) = p_sys_rhs(j, k, &
                                              & l) + mg_lev(1)%cond_${XYZ}$(${SF(FACE)}$)*pres_out(${NORM_DIR}$)
                                end if
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                #:endfor
            end if
        #:endfor

    end subroutine s_pout_rhs

    !> A pressure outlet's ghost holds pres_out, so the face correction pushes flow out against it
    subroutine s_pout_ghosts()

        integer :: j, k, l

        #:for NORM_DIR, XYZ, BC_COORDS in [(1, 'x', 'k, l'), (2, 'y', 'j, l'), (3, 'z', 'j, k')]
            if (has_pres_out(${NORM_DIR}$)) then
                #:for S, IP in [(1, 'proj_plane_ghost_lo'), (2, 'proj_plane_ghost_hi')]
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                    do l = plane_bounds(3, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(3, ${NORM_DIR}$, ${IP}$)%end
                        do k = plane_bounds(2, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(2, ${NORM_DIR}$, ${IP}$)%end
                            do j = plane_bounds(1, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(1, ${NORM_DIR}$, ${IP}$)%end
                                if (bc_face_${XYZ}$(${BC_COORDS}$, ${S}$) == BC_GHOST_EXTRAP) p_solved(j, k, &
                                    & l) = real(pres_out(${NORM_DIR}$), stp)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                #:endfor
            end if
        #:endfor

    end subroutine s_pout_ghosts

    !> proj_cons: slots of the face and cell arrays, and the storage
    impure subroutine s_cons_initialize()

        integer :: i

        nfq = num_fluids + num_dims + merge(3, 2, surface_tension .or. bubbles_euler)
        fq_b = nfq + 1
        if (bubbles_euler) nfq = nfq + eqn_idx%n - eqn_idx%bub%beg + 1
        fq_p = num_fluids + num_dims + 1
        fq_a = fq_p + 1
        fq_c = fq_a + 1
        fq_v = fq_a + 1
        carry_uf = bubbles_euler .and. num_fluids == 1
        a_idx = eqn_idx%adv%beg + merge(1, 0, bubbles_euler .and. num_fluids > 1)
        allocate (fq_var(nfq))
        do i = 1, num_fluids
            fq_var(i) = i
        end do
        do i = 1, num_dims
            fq_var(num_fluids + i) = eqn_idx%mom%beg + i - 1
        end do
        fq_var(fq_p) = eqn_idx%E
        fq_var(fq_a) = a_idx
        if (surface_tension) fq_var(fq_c) = eqn_idx%c
        if (bubbles_euler) fq_var(fq_v) = eqn_idx%alf
        do i = fq_b, nfq
            fq_var(i) = eqn_idx%bub%beg + i - fq_b
        end do
        mix_gam = gammas(1)
        mix_pi = pi_infs(1)
        if (num_fluids > 1) then
            i = merge(1, 2, bubbles_euler)
            mix_gam(i) = gammas(2)
            mix_pi(i) = pi_infs(2)
        end if
        mix_rho = 1
        if (num_fluids > 1) mix_rho(merge(1, 2, bubbles_euler)) = 2
        mix_g = 1._wp + 1._wp/mix_gam
        mix_pik = mix_pi/(mix_gam + 1._wp)
        ! Fluxes with the transport velocity w: partial densities, momenta, kinetic energy. Then, with the implicit velocity U:
        ! U, alpha_up U, p_up U, H U (H = Gamma(alpha_up) p_up + p_f), p_f, and the predictor and impedance weight
        cf_ke = num_fluids + num_dims + 1
        cf_u = cf_ke + 1; cf_au = cf_ke + 2; cf_pu = cf_ke + 3; cf_hu = cf_ke + 4
        cf_pf = cf_ke + 5; cf_uh = cf_ke + 6; cf_wl = cf_ke + 7; cf_c = cf_ke + 8; cf_w = cf_ke + 9; cf_j = cf_ke + 10
        ncf = merge(cf_w, cf_wl, surface_tension)
        if (well_balanced_st) ncf = cf_j
        cf_kd = ncf + 1
        if (proj_shock_diss > 0._wp) ncf = cf_kd
        cf_ub = ncf + 1
        cf_du = ncf + 2
        cf_vu = ncf + 3
        cf_b = ncf + 4
        if (bubbles_euler) ncf = cf_b + nfq - fq_b
        diss_reach = min(4, buff_size - 1)
        $:GPU_UPDATE(device='[fq_var, nfq, fq_p, fq_a, ncf, cf_ke, cf_u, cf_au, cf_pu, cf_hu, cf_pf, cf_uh, cf_wl]')
        $:GPU_UPDATE(device='[fq_c, cf_c, cf_w, cf_j, cf_kd, diss_reach, fq_b, cf_b, cf_ub, cf_du, fq_v, cf_vu, a_idx, carry_uf]')
        $:GPU_UPDATE(device='[mix_gam, mix_pi, mix_g, mix_pik, mix_rho]')
        @:ALLOCATE(fq(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end, 1:nfq, 1:2, &
                   & 1:num_dims))
        @:ALLOCATE(cf(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end, 1:ncf, &
                   & 1:num_dims))
        @:ALLOCATE(qb(0:m, 0:n, 0:p, 1:sys_size), cw(0:m, 0:n, 0:p, 1:cw_dvdp), src(0:m, 0:n, 0:p, eqn_idx%mom%beg:eqn_idx%E))
        @:ALLOCATE(dirk_y(0:m, 0:n, 0:p, 1:sys_size), dirk_b(0:m, 0:n, 0:p, 1:sys_size), dirk_f(0:m, 0:n, 0:p, 1:sys_size, 1:3))
        if (bubbles_euler) then
            @:ALLOCATE(bub_r(0:m, 0:n, 0:p, 1:nb))
        end if
        if (carry_uf) then
            @:ALLOCATE(dirk_uf(-1:m, -1:n, -1:p, 1:num_dims, 1:3))
            dirk_uf = 0._wp
            $:GPU_UPDATE(device='[dirk_uf]')
        end if
        if (proj_shock_diss > 0._wp) then
            @:ALLOCATE(line(0:m, 0:n, 0:p, 1:4))
            @:ALLOCATE(v_line(idwbuff(1)%beg:idwbuff(1)%end, idwbuff(2)%beg:idwbuff(2)%end, idwbuff(3)%beg:idwbuff(3)%end))
            v_line = 0._stp
            $:GPU_UPDATE(device='[v_line]')
            v_line_sf(1)%sf => v_line
            $:GPU_ENTER_DATA(copyin='[v_line_sf(1)%sf]')
            $:GPU_ENTER_DATA(attach='[v_line_sf(1)%sf]')
        end if
        p_floor = -1._wp
        dirk_f = 0._wp
        src = 0._wp
        cw = 0._wp
        $:GPU_UPDATE(device='[dirk_f, src, cw]')
        dirk_started = .false.

    end subroutine s_cons_initialize

    !> Keep the face states of direction id; the face between cells j and j+1 has its left state in qL(j), right in qR(j+1)
    subroutine s_cons_store_faces(id, qL_prim_rs_vf, qR_prim_rs_vf, q_prim_vf)

        integer, intent(in) :: id
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(in) :: qL_prim_rs_vf, qR_prim_rs_vf
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        real(wp), dimension(0:2), parameter :: ctr_coef = [37._wp/60._wp, -8._wp/60._wp, 1._wp/60._wp]  !< 6th-order centered
        real(wp) :: jump, th, uc, void, a, ncut
        integer :: i, j, k, l, o

        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (id == ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, o, jump, th, uc, void, a, ncut]', copyin='[ctr_coef]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            ! Shock sensor: the largest relative pressure jump of the three cell pairs about the face
                            jump = 0._wp
                            if (proj_shock_jump > 0._wp) then
                                $:GPU_LOOP(parallelism='[seq]')
                                do o = -1, 1
                                    jump = max(jump, f_cons_pjump(real(q_prim_vf(eqn_idx%E)%sf(${SF(' + o')}$), wp), &
                                               & real(q_prim_vf(eqn_idx%E)%sf(${SF(' + o + 1')}$), wp)))
                                end do
                            end if
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, nfq
                                if (jump > proj_shock_jump .and. proj_shock_jump > 0._wp) then
                                    fq(j, k, l, i, 1, ${NORM_DIR}$) = real(q_prim_vf(fq_var(i))%sf(j, k, l), wp)
                                    fq(j, k, l, i, 2, ${NORM_DIR}$) = real(q_prim_vf(fq_var(i))%sf(${SF(' + 1')}$), wp)
                                else
                                    fq(j, k, l, i, 1, ${NORM_DIR}$) = qL_prim_rs_vf(j, k, l, fq_var(i))
                                    fq(j, k, l, i, 2, ${NORM_DIR}$) = qR_prim_rs_vf(${SF(' + 1')}$, fq_var(i))
                                end if
                            end do
                            if (proj_centered > 0._wp .and. .not. (jump > proj_shock_jump .and. proj_shock_jump > 0._wp)) then
                                th = proj_centered*f_cons_smooth(q_prim_vf, j, k, l, ${NORM_DIR}$)
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = num_fluids + 1, num_fluids + num_dims
                                    uc = 0._wp
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do o = 0, 2
                                        uc = uc + ctr_coef(o)*real(q_prim_vf(fq_var(i))%sf(${SF(' - o')}$) + q_prim_vf(fq_var(i) &
                                                           & )%sf(${SF(' + 1 + o')}$), wp)
                                    end do
                                    fq(j, k, l, i, 1, ${NORM_DIR}$) = (1._wp - th)*fq(j, k, l, i, 1, ${NORM_DIR}$) + th*uc
                                    fq(j, k, l, i, 2, ${NORM_DIR}$) = (1._wp - th)*fq(j, k, l, i, 2, ${NORM_DIR}$) + th*uc
                                end do
                            end if
                            if (bubbles_euler) then
                                ! Cell values where a reconstruction leaves a negative radius, number density or volume, and the
                                ! void fraction of the reconstructed bubbles, so that uniform bubbles stay uniform
                                $:GPU_LOOP(parallelism='[seq]')
                                do o = 1, 2
                                    if (num_fluids == 1) fq(j, k, l, fq_a, o, ${NORM_DIR}$) = 0._wp
                                    void = f_cons_face_void(j, k, l, o, ${NORM_DIR}$)
                                    a = fq(j, k, l, fq_a, o, ${NORM_DIR}$)
                                    if (min(void, fq(j, k, l, 1, o, ${NORM_DIR}$), 1._wp - a - void) <= 0._wp .or. min(a, fq(j, &
                                        & k, l, min(2, num_fluids), o, ${NORM_DIR}$)) < 0._wp) then
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do i = 1, nfq
                                            if (o == 1) then
                                                fq(j, k, l, i, o, ${NORM_DIR}$) = real(q_prim_vf(fq_var(i))%sf(j, k, l), wp)
                                            else
                                                fq(j, k, l, i, o, ${NORM_DIR}$) = real(q_prim_vf(fq_var(i))%sf(${SF(' + 1')}$), wp)
                                            end if
                                        end do
                                        if (num_fluids == 1) fq(j, k, l, fq_a, o, ${NORM_DIR}$) = 0._wp
                                        void = f_cons_face_void(j, k, l, o, ${NORM_DIR}$)
                                    end if
                                    ! At most twice the cell's number density (van Leer's bound), or its outflow could empty a cell
                                    ! with few bubbles however small dt is. The liquid fills the freed volume at its own density
                                    if (o == 1) then
                                        ncut = 2._wp*real(q_prim_vf(eqn_idx%n)%sf(j, k, l), wp)
                                    else
                                        ncut = 2._wp*real(q_prim_vf(eqn_idx%n)%sf(${SF(' + 1')}$), wp)
                                    end if
                                    if (fq(j, k, l, nfq, o, ${NORM_DIR}$) > ncut) then
                                        ncut = void*ncut/fq(j, k, l, nfq, o, ${NORM_DIR}$)
                                        a = 1._wp - fq(j, k, l, fq_a, o, ${NORM_DIR}$)
                                        fq(j, k, l, 1, o, ${NORM_DIR}$) = fq(j, k, l, 1, o, ${NORM_DIR}$)*(a - ncut)/(a - void)
                                        fq(j, k, l, nfq, o, ${NORM_DIR}$) = fq(j, k, l, nfq, o, ${NORM_DIR}$)*ncut/void
                                        void = ncut
                                    end if
                                    fq(j, k, l, fq_v, o, ${NORM_DIR}$) = void
                                end do
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_cons_store_faces

    !> Void fraction 4/3 pi n <R^3> of face state s of direction d, or -1 if its number density or one of its radii is negative
    function f_cons_face_void(j, k, l, s, d) result(a)

        $:GPU_ROUTINE(function_name='f_cons_face_void', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: j, k, l, s, d
        real(wp)            :: a, r
        integer             :: q
        logical             :: ok

        a = 0._wp
        ok = fq(j, k, l, nfq, s, d) >= 0._wp
        $:GPU_LOOP(parallelism='[seq]')
        do q = 1, nb
            r = fq(j, k, l, fq_b + qbmm_idx%rs(q) - eqn_idx%bub%beg, s, d)
            ok = ok .and. r > 0._wp
            a = a + weight(q)*r**3
        end do
        a = merge(4._wp/3._wp*pi*fq(j, k, l, nfq, s, d)*a, -1._wp, ok)

    end function f_cons_face_void

    !> 1 where the flow about face j+1/2 of direction dir is smooth, falling to 0 at a pressure jump per cell of 5% of |p| +
    !! Pi/Gamma and at once where a volume fraction changes across the face's four nearest cells
    function f_cons_smooth(q_prim_vf, j, k, l, dir) result(th)

        $:GPU_ROUTINE(function_name='f_cons_smooth', parallelism='[seq]', cray_inline=True)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer, intent(in)                                 :: j, k, l, dir
        real(wp)                                            :: th, gam, pinf, pa, pb, aa, ab, va, vb
        integer                                             :: o, x, y, z

        x = merge(1, 0, dir == 1)
        y = merge(1, 0, dir == 2)
        z = merge(1, 0, dir == 3)
        th = 1._wp
        $:GPU_LOOP(parallelism='[seq]')
        do o = -1, 1
            pa = real(q_prim_vf(eqn_idx%E)%sf(j + o*x, k + o*y, l + o*z), wp)
            pb = real(q_prim_vf(eqn_idx%E)%sf(j + (o + 1)*x, k + (o + 1)*y, l + (o + 1)*z), wp)
            call s_cons_volumes(q_prim_vf, j + o*x, k + o*y, l + o*z, aa, va)
            call s_cons_volumes(q_prim_vf, j + (o + 1)*x, k + (o + 1)*y, l + (o + 1)*z, ab, vb)
            call s_cons_mix(aa, va, gam, pinf)
            th = min(th, 1._wp - abs(pb - pa)/max(5.e-2_wp*(min(abs(pa), abs(pb)) + pinf/gam), sgm_eps))
            if (max(abs(ab - aa), abs(vb - va)) > 1.e-3_wp) th = 0._wp
        end do
        th = max(th, 0._wp)

    end function f_cons_smooth

    !> Relative pressure jump between two cells, |p_b - p_a| over the smaller |p|
    pure function f_cons_pjump(pa, pb) result(jump)

        $:GPU_ROUTINE(function_name='f_cons_pjump', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: pa, pb
        real(wp)             :: jump

        jump = abs(pb - pa)/max(min(abs(pa), abs(pb)), sgm_eps)

    end function f_cons_pjump

    !> Mixture density of cell (j, k, l) from its partial densities
    function f_cons_rho(q_cons_vf, j, k, l) result(rho)

        $:GPU_ROUTINE(function_name='f_cons_rho', parallelism='[seq]', cray_inline=True)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        integer, intent(in)                                 :: j, k, l
        real(wp)                                            :: rho

        if (num_fluids == 1) then
            rho = real(q_cons_vf(1)%sf(j, k, l), wp)
        else
            rho = real(q_cons_vf(1)%sf(j, k, l) + q_cons_vf(2)%sf(j, k, l), wp)
        end if

    end function f_cons_rho

    !> Volume fraction a of phase A in cell (j, k, l), and the void fraction v of its bubbles
    subroutine s_cons_volumes(q_cons_vf, j, k, l, a, v)

        $:GPU_ROUTINE(function_name='s_cons_volumes', parallelism='[seq]', cray_inline=True)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        integer, intent(in)                                 :: j, k, l
        real(wp), intent(out)                               :: a, v

        a = 0._wp
        v = 0._wp
        if (num_fluids > 1) a = real(q_cons_vf(a_idx)%sf(j, k, l), wp)
        if (bubbles_euler) v = real(q_cons_vf(eqn_idx%alf)%sf(j, k, l), wp)

    end subroutine s_cons_volumes

    !> Volume fraction in slot i of the advected ones, from a and v
    pure function f_cons_alpha(i, a, v) result(alpha)

        $:GPU_ROUTINE(function_name='f_cons_alpha', parallelism='[seq]', cray_inline=True)

        integer, intent(in)  :: i
        real(wp), intent(in) :: a, v
        real(wp)             :: alpha

        alpha = 1._wp - a - v
        if (num_fluids > 1 .and. i == a_idx) alpha = a
        if (bubbles_euler .and. i == eqn_idx%alf) alpha = v

    end function f_cons_alpha

    !> Keep the volume fractions of phase A and of the bubbles, and what they leave, off zero
    pure subroutine s_cons_clip(a, v)

        $:GPU_ROUTINE(function_name='s_cons_clip', parallelism='[seq]', cray_inline=True)

        real(wp), intent(inout) :: a, v
        real(wp), parameter     :: a_min = 1.e-12_wp

        if (bubbles_euler) v = min(max(v, a_min), 1._wp - a_min)
        if (num_fluids > 1) a = min(max(a, a_min), 1._wp - v - a_min)

    end subroutine s_cons_clip

    !> Mixture Gamma and Pi at the volume fraction a of phase A and the void fraction v
    pure subroutine s_cons_mix(a, v, gam, pinf)

        $:GPU_ROUTINE(function_name='s_cons_mix', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in)  :: a, v
        real(wp), intent(out) :: gam, pinf

        gam = a*mix_gam(1) + (1._wp - a - v)*mix_gam(2)
        pinf = a*mix_pi(1) + (1._wp - a - v)*mix_pi(2)

    end subroutine s_cons_mix

    !> Kapila-model modulus factor B = rho e + p + (Gamma' p + Pi') K, which sets the acoustic impedance. The bubbles keep their
    !! volume: they respond through their own dynamics
    pure function f_cons_modulus(a, v, pres) result(bmod)

        $:GPU_ROUTINE(function_name='f_cons_modulus', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: a, v, pres
        real(wp)             :: bmod, gam, pinf, z1, z2, kap

        call s_cons_mix(a, v, gam, pinf)
        ! Phase moduli floored: trace gas under tension must not make K singular
        z1 = mix_g(1)*max(pres + mix_pik(1), p_floor)
        z2 = mix_g(2)*max(pres + mix_pik(2), p_floor)
        kap = a*((1._wp - a)*(z2 - z1) + v*z1)/(a*z2 + (1._wp - a - v)*z1)
        bmod = gam*pres + pinf + pres
        bmod = max(bmod + ((mix_gam(1) - mix_gam(2))*pres + mix_pi(1) - mix_pi(2))*kap + v*(mix_gam(2)*pres + mix_pi(2)), &
                   & 1.e-3_wp*bmod)

    end function f_cons_modulus

    !> Acoustic impedance of cell (j, k, l) from its conservative state
    function f_cons_impedance(q_cons_vf, j, k, l) result(z)

        $:GPU_ROUTINE(function_name='f_cons_impedance', parallelism='[seq]', cray_inline=True)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        integer, intent(in)                                 :: j, k, l
        real(wp)                                            :: z, rho, a, v, gam, pinf

        rho = max(f_cons_rho(q_cons_vf, j, k, l), sgm_eps)
        call s_cons_volumes(q_cons_vf, j, k, l, a, v)
        call s_cons_mix(a, v, gam, pinf)
        z = sqrt(rho*f_cons_modulus(a, v, f_cons_pressure(q_cons_vf, j, k, l))/gam)

    end function f_cons_impedance

    !> Pressure of cell (j, k, l) from its conservative state (that of phases A and B)
    function f_cons_pressure(q_cons_vf, j, k, l) result(pres)

        $:GPU_ROUTINE(function_name='f_cons_pressure', parallelism='[seq]', cray_inline=True)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        integer, intent(in)                                 :: j, k, l
        real(wp)                                            :: pres, rho, a, v, gam, pinf, ke
        integer                                             :: i

        rho = max(f_cons_rho(q_cons_vf, j, k, l), sgm_eps)
        call s_cons_volumes(q_cons_vf, j, k, l, a, v)
        call s_cons_mix(a, v, gam, pinf)
        ke = 0._wp
        $:GPU_LOOP(parallelism='[seq]')
        do i = eqn_idx%mom%beg, eqn_idx%mom%end
            ke = ke + 0.5_wp*real(q_cons_vf(i)%sf(j, k, l), wp)**2/rho
        end do
        pres = (real(q_cons_vf(eqn_idx%E)%sf(j, k, l), wp) - ke - pinf)/gam

    end function f_cons_pressure

    !> Conservative stage: one backward-Euler step of size h from the state in q_cons_vf. Mass and momentum move with the transport
    !! face velocity w, alpha and energy with the implicit face velocity U(p); p is the root of the total-energy balance written as
    !! an EOS defect, found by Picard iterations on the SPD projection operator (multigrid)
    impure subroutine s_cons_stage(q_cons_vf, bc_type, pb_in, mv_in, q_T_sf, h, converged)

        type(scalar_field), dimension(sys_size), intent(inout)                                     :: q_cons_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in)                                 :: bc_type
        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in
        type(scalar_field), intent(inout)                                                          :: q_T_sf
        real(wp), intent(in)                                                                       :: h
        logical, intent(out)                                                                       :: converged
        real(wp)                                                                                   :: excess, res
        integer                                                                                    :: it, iters

        call s_cons_base(q_cons_vf)
        call s_populate_scalar_buffers(bc_type, p_solved_sf)
        if (any(has_pres_out)) call s_pout_ghosts()
        if (proj_shock_diss > 0._wp) call s_cons_diss_coef(q_cons_vf)

        do it = 0, proj_newton_max
            call s_cons_transport(q_cons_vf, h)
            converged = .false.
            call s_cons_check(q_cons_vf, h)
            if (cons_rejected) return
            call s_populate_variables_buffers(bc_type, q_cons_vf, pb_in, mv_in, q_T_sf)
            if (bubbles_euler) call s_cons_bubbles(q_cons_vf, bc_type, h)
            if (cons_rejected) return
            call s_cons_faces(q_cons_vf, h)
            if (proj_shock_diss > 0._wp) call s_cons_diss(q_cons_vf, bc_type, h)
            call s_cons_residual(q_cons_vf, h, excess)
            ! One solve at least: iterate 0 moves mass with the lagged w but alpha with U, which breaks interface equilibrium
            converged = it > 0 .and. excess <= 0._wp
            if (converged .or. it == proj_newton_max) exit
            cons_rejected = excess >= huge(1._wp)
            if (cons_rejected) return
            call s_projection_conductances()
            call s_mg_set_operator()
            call s_mg_solve(p_sys_rhs, p_guess, iters, res)
            proj_pcg_iters = proj_pcg_iters + iters
            proj_pcg_res = max(proj_pcg_res, res)
            call s_cons_update_pressure(bc_type, h)
        end do
        call s_cons_finish(q_cons_vf, h)

    end subroutine s_cons_stage

    !> Reject the stage if the transport velocity w carries more than a cell's volume out of it, or leaves a cell without mass (or
    !! with a NaN)
    impure subroutine s_cons_check(q_cons_vf, h)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp), intent(in)                                :: h
        real(wp)                                            :: out, bad, bad_glb
        integer                                             :: j, k, l

        bad = 0._wp
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, out]', reduction='[[bad]]', reductionOp='[max]', copyin='[h]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    out = (max(u_face(j, k, l, 1), 0._wp) - min(u_face(j - 1, k, l, 1), 0._wp))/dx(j)
                    if (num_dims > 1) out = out + (max(u_face(j, k, l, 2), 0._wp) - min(u_face(j, k - 1, l, 2), 0._wp))/dy(k)
                    if (num_dims > 2) out = out + (max(u_face(j, k, l, 3), 0._wp) - min(u_face(j, k, l - 1, 3), 0._wp))/dz(l)
                    if (.not. (h*out <= 1._wp .and. f_cons_rho(q_cons_vf, j, k, l) > 0._wp)) bad = 1._wp
                    if (bubbles_euler) then
                        if (.not. q_cons_vf(eqn_idx%n)%sf(j, k, l) > 0._stp) bad = 1._wp
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        call s_mpi_allreduce_max(bad, bad_glb)
        cons_rejected = bad_glb > 0._wp

    end subroutine s_cons_check

    !> proj_shock_diss: coefficient theta kappa of the implicit acoustic dissipation p_f -= theta kappa (u_b - u_a), with kappa =
    !! Z_a Z_b/(Z_a + Z_b) of the acoustic Riemann solver. theta = min(1, 1.5 r)^4 min(1, s)^4: r = |dp|/(2 kappa |du|) is 1 across
    !! a shock or sound wave and O(Mach) in low-Mach flow; s is the largest |dp|/(|p| + Pi/Gamma) within diss_reach faces along the
    !! line, over proj_shock_diss, so sound of moderate amplitude is spared but not the ringing beside a shock
    impure subroutine s_cons_diss_coef(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp)                                            :: kap, dp, du, s, scl_a, scl_b, kd, kd_max, kd_glb
        integer                                             :: j, k, l, o, mom_idx

        diss_on = .false.
        #:for NORM_DIR, STENCIL_VAR, LAST, COORDS in &
                [(1, 'j', 'm', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'n', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'p', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                kd_max = 0._wp
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, o, kap, dp, du, s, scl_a, scl_b, kd]', reduction='[[kd_max]]', &
                                    & reductionOp='[max]', copyin='[mom_idx]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            ! kappa = wl Z_a, with the pressure weight wl = Z_b/(Z_a + Z_b)
                            kap = cf(j, k, l, cf_wl, ${NORM_DIR}$)*f_cons_impedance(q_cons_vf, j, k, l)
                            dp = real(p_solved(${SF(' + 1')}$), wp) - real(p_solved(j, k, l), wp)
                            if (well_balanced_st) dp = dp - cf(j, k, l, cf_j, ${NORM_DIR}$)
                            du = f_cons_vel(q_cons_vf, mom_idx, ${SF(' + 1')}$) - f_cons_vel(q_cons_vf, mom_idx, j, k, l)
                            s = 0._wp
                            scl_a = f_cons_pscale(q_cons_vf, ${SF(' - diss_reach')}$)
                            $:GPU_LOOP(parallelism='[seq]')
                            do o = -diss_reach, diss_reach
                                scl_b = f_cons_pscale(q_cons_vf, ${SF(' + o + 1')}$)
                                s = max(s, abs(real(p_solved(${SF(' + o + 1')}$), wp) - real(p_solved(${SF(' + o')}$), &
                                        & wp))/max(min(scl_a, scl_b), sgm_eps))
                                scl_a = scl_b
                            end do
                            kd = kap*(min(1._wp, 1.5_wp*abs(dp)/max(2._wp*kap*abs(du), sgm_eps))*min(1._wp, s/proj_shock_diss))**4
                            ! No jump to dissipate at a domain boundary: the ghost velocity mirrors the cell
                            if ((${SV}$ == -1 .and. .not. seam_lo(${NORM_DIR}$)) .or. (${SV}$ == ${LAST}$ &
                                & .and. .not. seam_hi(${NORM_DIR}$))) kd = 0._wp
                            cf(j, k, l, cf_kd, ${NORM_DIR}$) = kd
                            kd_max = max(kd_max, kd/kap)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
                call s_mpi_allreduce_max(kd_max, kd_glb)
                diss_on(${NORM_DIR}$) = kd_glb > 1.e-12_wp
            end if
        #:endfor

    end subroutine s_cons_diss_coef

    !> Velocity component of conservative variable mom_idx in cell (j, k, l)
    function f_cons_vel(q_cons_vf, mom_idx, j, k, l) result(vel)

        $:GPU_ROUTINE(function_name='f_cons_vel', parallelism='[seq]', cray_inline=True)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        integer, intent(in)                                 :: mom_idx, j, k, l
        real(wp)                                            :: vel

        vel = real(q_cons_vf(mom_idx)%sf(j, k, l), wp)/max(f_cons_rho(q_cons_vf, j, k, l), sgm_eps)

    end function f_cons_vel

    !> Pressure scale |p| + Pi/Gamma of cell (j, k, l)
    function f_cons_pscale(q_cons_vf, j, k, l) result(scl)

        $:GPU_ROUTINE(function_name='f_cons_pscale', parallelism='[seq]', cray_inline=True)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        integer, intent(in)                                 :: j, k, l
        real(wp)                                            :: scl, a, v, gam, pinf

        call s_cons_volumes(q_cons_vf, j, k, l, a, v)
        call s_cons_mix(a, v, gam, pinf)
        scl = abs(real(p_solved(j, k, l), wp)) + pinf/gam

    end function f_cons_pscale

    !> h times the net dissipative momentum flux out of cell (j, k, l) in direction d, for the velocity in v_line
    pure function f_cons_diss_flux(d, j, k, l, h) result(flux)

        $:GPU_ROUTINE(function_name='f_cons_diss_flux', parallelism='[seq]', cray_inline=True)

        integer, intent(in)  :: d, j, k, l
        real(wp), intent(in) :: h
        real(wp)             :: flux, v

        v = real(v_line(j, k, l), wp)
        select case (d)
        case (1)
            flux = cf(j, k, l, cf_kd, 1)*(v - real(v_line(j + 1, k, l), wp)) + cf(j - 1, k, l, cf_kd, 1)*(v - real(v_line(j - 1, &
                      & k, l), wp))
        case (2)
            flux = cf(j, k, l, cf_kd, 2)*(v - real(v_line(j, k + 1, l), wp)) + cf(j, k - 1, l, cf_kd, 2)*(v - real(v_line(j, &
                      & k - 1, l), wp))
        case default
            flux = cf(j, k, l, cf_kd, 3)*(v - real(v_line(j, k, l + 1), wp)) + cf(j, k, l - 1, cf_kd, 3)*(v - real(v_line(j, k, &
                      & l - 1), wp))
        end select
        flux = h*flux

    end function f_cons_diss_flux

    !> proj_shock_diss: subtract theta kappa (u_b - u_a) at the new time level from the face pressures and their work. The normal
    !! velocity u solves rho u + h div(p_f) = m*, an SPD system coupled only along direction d, by Jacobi-preconditioned CG. The
    !! same p_f enters momentum and energy, so the tolerance affects neither conservation nor the EOS consistency
    impure subroutine s_cons_diss(q_cons_vf, bc_type, h)

        type(scalar_field), dimension(sys_size), intent(in)        :: q_cons_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp), intent(in)                                       :: h
        real(wp)                                                   :: rhs, rho, fcap, rz, rz_new, rz_tol, dq, step, beta, loc, dpf
        integer                                                    :: j, k, l, d, it, mom_idx

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            d = ${NORM_DIR}$
            if (diss_on(d)) then
                mom_idx = eqn_idx%mom%beg + d - 1
                ! Start from the velocity without the dissipation
                loc = 0._wp
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, rhs, rho, fcap]', reduction='[[loc]]', reductionOp='[+]', &
                                    & copyin='[d, mom_idx, h]')
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            rho = max(f_cons_rho(q_cons_vf, j, k, l), sgm_eps)
                            fcap = 0._wp
                            if (well_balanced_st) fcap = f_cons_capillary_force(d, j, k, l)
                            rhs = real(q_cons_vf(mom_idx)%sf(j, k, l), wp) - h*(f_cons_div_dir(cf_pf, d, j, k, l) - fcap)
                            line(j, k, l, ln_x) = rhs/rho
                            v_line(j, k, l) = real(line(j, k, l, ln_x), stp)
                            line(j, k, l, ln_diag) = rho*d${XYZ}$(${SV}$) + h*(cf(j, k, l, cf_kd, d) + cf(${SF(' - 1')}$, cf_kd, d))
                            loc = loc + (rhs*d${XYZ}$(${SV}$))**2/line(j, k, l, ln_diag)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
                call s_mpi_allreduce_sum(loc, rz_tol)
                call s_populate_scalar_buffers(bc_type, v_line_sf)
                loc = 0._wp
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', reduction='[[loc]]', reductionOp='[+]', copyin='[d, h]')
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            line(j, k, l, ln_r) = -f_cons_diss_flux(d, j, k, l, h)
                            loc = loc + line(j, k, l, ln_r)**2/line(j, k, l, ln_diag)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
                call s_mpi_allreduce_sum(loc, rz)
                rz_tol = max((min(1.e-6_wp, 1.e-2_wp*proj_eta))**2*rz, epsilon(1._wp)**2*rz_tol)
                beta = 0._wp
                do it = 1, diss_max_iter
                    if (rz <= rz_tol) exit
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', copyin='[beta]')
                    do l = 0, p
                        do k = 0, n
                            do j = 0, m
                                v_line(j, k, l) = real(line(j, k, l, ln_r)/line(j, k, l, ln_diag) + beta*line(j, k, l, ln_q), stp)
                                line(j, k, l, ln_q) = real(v_line(j, k, l), wp)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                    call s_populate_scalar_buffers(bc_type, v_line_sf)
                    loc = 0._wp
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', reduction='[[loc]]', reductionOp='[+]', copyin='[d, h]')
                    do l = 0, p
                        do k = 0, n
                            do j = 0, m
                                loc = loc + line(j, k, l, ln_q)*f_cons_diss_op(d, j, k, l, h)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                    call s_mpi_allreduce_sum(loc, dq)
                    step = rz/dq
                    loc = 0._wp
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', reduction='[[loc]]', reductionOp='[+]', &
                                        & copyin='[d, h, step]')
                    do l = 0, p
                        do k = 0, n
                            do j = 0, m
                                line(j, k, l, ln_x) = line(j, k, l, ln_x) + step*line(j, k, l, ln_q)
                                line(j, k, l, ln_r) = line(j, k, l, ln_r) - step*f_cons_diss_op(d, j, k, l, h)
                                loc = loc + line(j, k, l, ln_r)**2/line(j, k, l, ln_diag)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                    call s_mpi_allreduce_sum(loc, rz_new)
                    beta = rz_new/rz
                    rz = rz_new
                end do

                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            v_line(j, k, l) = real(line(j, k, l, ln_x), stp)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
                call s_populate_scalar_buffers(bc_type, v_line_sf)
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, dpf]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            dpf = cf(j, k, l, cf_kd, ${NORM_DIR}$)*(real(v_line(${SF(' + 1')}$), wp) - real(v_line(j, k, l), wp))
                            cf(j, k, l, cf_pf, ${NORM_DIR}$) = cf(j, k, l, cf_pf, ${NORM_DIR}$) - dpf
                            cf(j, k, l, cf_hu, ${NORM_DIR}$) = cf(j, k, l, cf_hu, ${NORM_DIR}$) - dpf*cf(j, k, l, cf_u, &
                               & ${NORM_DIR}$)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_cons_diss

    !> The operator of s_cons_diss applied to v_line in cell (j, k, l): the diagonal holds the width-weighted mass and both faces
    pure function f_cons_diss_op(d, j, k, l, h) result(av)

        $:GPU_ROUTINE(function_name='f_cons_diss_op', parallelism='[seq]', cray_inline=True)

        integer, intent(in)  :: d, j, k, l
        real(wp), intent(in) :: h
        real(wp)             :: av, kd

        select case (d)
        case (1)
            kd = cf(j, k, l, cf_kd, 1) + cf(j - 1, k, l, cf_kd, 1)
        case (2)
            kd = cf(j, k, l, cf_kd, 2) + cf(j, k - 1, l, cf_kd, 2)
        case default
            kd = cf(j, k, l, cf_kd, 3) + cf(j, k, l - 1, cf_kd, 3)
        end select
        av = (line(j, k, l, ln_diag) - h*kd)*real(v_line(j, k, l), wp) + f_cons_diss_flux(d, j, k, l, h)

    end function f_cons_diss_op

    !> Base state, its modulus factor, the face impedance weights and the pressure iterate p_solved = p^n
    impure subroutine s_cons_base(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp)                                            :: za, zb, pres, a, v
        integer                                             :: i, j, k, l

        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, a, v]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, sys_size
                        qb(j, k, l, i) = real(q_cons_vf(i)%sf(j, k, l), wp)
                    end do
                    cw(j, k, l, cw_pbase) = f_cons_pressure(q_cons_vf, j, k, l)
                    call s_cons_volumes(q_cons_vf, j, k, l, a, v)
                    cw(j, k, l, cw_abase) = a
                    cw(j, k, l, cw_anew) = a
                    cw(j, k, l, cw_vbase) = v
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        ! Floor of p + pi_k in the phase isentropes and moduli: 1% of the lowest initial pressure, unless that is a tension. Floor
        ! of each phase's density: 1% of its lowest initial value where it fills most of a cell
        if (p_floor < 0._wp) then
            $:GPU_UPDATE(host='[cw, qb]')
            call s_mpi_allreduce_max(maxval(cw(0:m,0:n,0:p,cw_pbase)), pres)
            call s_mpi_allreduce_min(1.e-2_wp*max(minval(cw(0:m,0:n,0:p,cw_pbase)), 1.e-4_wp*pres, sgm_eps), p_floor)
            rho_floor = sgm_eps
            do i = 1, merge(2, 0, num_fluids > 1)
                a = huge(a)
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            v = cw(j, k, l, cw_abase)
                            if (i == 2) v = 1._wp - v - cw(j, k, l, cw_vbase)
                            if (v > 0.5_wp) a = min(a, qb(j, k, l, mix_rho(i))/v)
                        end do
                    end do
                end do
                call s_mpi_allreduce_min(a, v)
                if (v < huge(v)) rho_floor(i) = 1.e-2_wp*v
            end do
            $:GPU_UPDATE(device='[p_floor, rho_floor]')
        end if
        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    cw(j, k, l, cw_b) = f_cons_modulus(cw(j, k, l, cw_abase), cw(j, k, l, cw_vbase), cw(j, k, l, cw_pbase))
                    p_solved(j, k, l) = real(cw(j, k, l, cw_pbase), stp)
                    if (bubbles_euler) then
                        cw(j, k, l, cw_pit) = cw(j, k, l, cw_pbase)
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, nb
                            bub_r(j, k, l, i) = qb(j, k, l, qbmm_idx%rs(i))/qb(j, k, l, eqn_idx%n)
                        end do
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        ! Impedance-weighted face pressure: p_f = wl p_L + (1 - wl) p_R with wl = Z_R/(Z_L + Z_R)
        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, za, zb]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            za = f_cons_impedance(q_cons_vf, j, k, l)
                            zb = f_cons_impedance(q_cons_vf, ${SF(' + 1')}$)
                            cf(j, k, l, cf_wl, ${NORM_DIR}$) = zb/(za + zb)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_cons_base

    !> Partial densities and momenta transported from the base with the face velocity w = u_face, and the kinetic-energy transport
    subroutine s_cons_transport(q_cons_vf, h)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(in)                                   :: h
        real(wp)                                               :: w, mflux, ke_up, fked
        integer                                                :: i, j, k, l, s

        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            if (num_dims >= ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, s, w, mflux, ke_up]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            w = u_face(j, k, l, ${NORM_DIR}$)
                            s = merge(1, 2, w >= 0._wp)
                            mflux = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_fluids
                                cf(j, k, l, i, ${NORM_DIR}$) = fq(j, k, l, i, s, ${NORM_DIR}$)*w
                                mflux = mflux + cf(j, k, l, i, ${NORM_DIR}$)
                            end do
                            ke_up = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_dims
                                cf(j, k, l, num_fluids + i, ${NORM_DIR}$) = mflux*fq(j, k, l, num_fluids + i, s, ${NORM_DIR}$)
                                ke_up = ke_up + fq(j, k, l, num_fluids + i, s, ${NORM_DIR}$)**2
                            end do
                            cf(j, k, l, cf_ke, ${NORM_DIR}$) = 0.5_wp*mflux*ke_up
                            if (bubbles_euler) then
                                ! n R and n V ride on the flux of n, in the last slot
                                cf(j, k, l, ncf, ${NORM_DIR}$) = fq(j, k, l, nfq, s, ${NORM_DIR}$)*w
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 0, 2*nb - 1
                                    cf(j, k, l, cf_b + i, ${NORM_DIR}$) = cf(j, k, l, ncf, ${NORM_DIR}$)*fq(j, k, l, fq_b + i, s, &
                                       & ${NORM_DIR}$)
                                end do
                            end if
                            if (surface_tension) then
                                cf(j, k, l, cf_c, ${NORM_DIR}$) = fq(j, k, l, fq_c, s, ${NORM_DIR}$)*w
                                cf(j, k, l, cf_w, ${NORM_DIR}$) = w
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, fked]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, num_fluids + num_dims
                        q_cons_vf(f_cons_qidx(i))%sf(j, k, l) = real(qb(j, k, l, f_cons_qidx(i)) - h*f_cons_div(i, j, k, l), stp)
                    end do
                    cw(j, k, l, cw_fked) = h*f_cons_div(cf_ke, j, k, l)
                    if (bubbles_euler) then
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = eqn_idx%bub%beg, eqn_idx%n
                            q_cons_vf(i)%sf(j, k, l) = real(qb(j, k, l, i) - h*f_cons_div(cf_b + i - eqn_idx%bub%beg, j, k, l), stp)
                        end do
                    end if
                    ! The colour function is advected: c_t + div(c w) = c div(w)
                    if (surface_tension) q_cons_vf(eqn_idx%c)%sf(j, k, l) = real(qb(j, k, l, eqn_idx%c) - h*(f_cons_div(cf_c, j, &
                        & k, l) - qb(j, k, l, eqn_idx%c)*f_cons_div(cf_w, j, k, l)), stp)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_cons_transport

    !> Conservative variable of transport slot i: partial densities, then momenta
    pure function f_cons_qidx(i) result(q_idx)

        $:GPU_ROUTINE(function_name='f_cons_qidx', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: i
        integer             :: q_idx

        q_idx = merge(i, eqn_idx%mom%beg + i - num_fluids - 1, i <= num_fluids)

    end function f_cons_qidx

    !> Divergence of face slot c of cf in cell (j, k, l)
    pure function f_cons_div(c, j, k, l) result(div)

        $:GPU_ROUTINE(function_name='f_cons_div', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: c, j, k, l
        real(wp)            :: div

        div = (cf(j, k, l, c, 1) - cf(j - 1, k, l, c, 1))/dx(j)
        if (num_dims > 1) div = div + (cf(j, k, l, c, 2) - cf(j, k - 1, l, c, 2))/dy(k)
        if (num_dims > 2) div = div + (cf(j, k, l, c, 3) - cf(j, k, l - 1, c, 3))/dz(l)

    end function f_cons_div

    !> Implicit face velocity U = uhat - h grad(p)/rho_f, face pressure and the alpha, pressure and enthalpy fluxes with U
    subroutine s_cons_faces(q_cons_vf, h)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp), intent(in)                                :: h
        real(wp)                                            :: rho_a, rho_b, uhat, u_f, pf, a_up, v_up, p_up, gam, pinf, pjump
        integer                                             :: j, k, l, s, mom_idx

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                $:GPU_PARALLEL_LOOP(collapse=3, &
                                    & private='[j, k, l, s, rho_a, rho_b, uhat, u_f, pf, a_up, v_up, p_up, gam, pinf, pjump]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            rho_a = f_cons_rho(q_cons_vf, j, k, l)
                            rho_b = f_cons_rho(q_cons_vf, ${SF(' + 1')}$)
                            uhat = real(q_cons_vf(mom_idx)%sf(j, k, l) + q_cons_vf(mom_idx)%sf(${SF(' + 1')}$), &
                                        & wp)/max(rho_a + rho_b, sgm_eps)
                            ! The face velocity is a state of its own, so its difference from the cells' does not depend on h
                            if (carry_uf) uhat = uhat + cf(j, k, l, cf_du, ${NORM_DIR}$)
                            ! The capillary jump offsets the pressure difference (balanced-force CSF)
                            pjump = 0._wp
                            if (well_balanced_st) pjump = cf(j, k, l, cf_j, ${NORM_DIR}$)
                            u_f = uhat - f_face_dvel_p(rho_a, rho_b, 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), &
                                                       & real(p_solved(j, k, l), wp), real(p_solved(${SF(' + 1')}$), wp) - pjump, h)
                            if (f_wall_face(f_face_bc(${NORM_DIR}$, j, k, l))) then
                                uhat = 0._wp
                                u_f = 0._wp
                            end if
                            pf = cf(j, k, l, cf_wl, ${NORM_DIR}$)*real(p_solved(j, k, l), wp) + (1._wp - cf(j, k, l, cf_wl, &
                                    & ${NORM_DIR}$))*real(p_solved(${SF(' + 1')}$), wp)
                            s = merge(1, 2, u_face(j, k, l, ${NORM_DIR}$) >= 0._wp)
                            a_up = fq(j, k, l, fq_a, s, ${NORM_DIR}$)
                            p_up = fq(j, k, l, fq_p, s, ${NORM_DIR}$)
                            v_up = 0._wp
                            if (bubbles_euler) then
                                v_up = fq(j, k, l, fq_v, s, ${NORM_DIR}$)
                                cf(j, k, l, cf_vu, ${NORM_DIR}$) = v_up*u_f
                            end if
                            call s_cons_mix(a_up, v_up, gam, pinf)
                            cf(j, k, l, cf_u, ${NORM_DIR}$) = u_f
                            cf(j, k, l, cf_au, ${NORM_DIR}$) = a_up*u_f
                            cf(j, k, l, cf_pu, ${NORM_DIR}$) = p_up*u_f
                            cf(j, k, l, cf_hu, ${NORM_DIR}$) = (gam*p_up + pf)*u_f
                            cf(j, k, l, cf_pf, ${NORM_DIR}$) = pf
                            cf(j, k, l, cf_uh, ${NORM_DIR}$) = uhat
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_cons_faces

    !> Sub-grid bubbles: one implicit step of size h of every bin's radial equation (Rayleigh-Plesset or Keller-Miksis), forced by
    !! the pressure iterate, from the transported radii and velocities in q_cons_vf, which it replaces. It must be this same
    !! implicit step: split or sub-cycled bubbles are unstable or ring against the liquid's compressibility. The density and void
    !! fraction of the radial equation are those of the bubbly liquid alone. Sets the void fraction, its compliance dv/dp and the
    !! mixture pressure (p_solved, with ghosts), as HLLC forms it
    impure subroutine s_cons_bubbles(q_cons_vf, bc_type, h)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp), intent(in) :: h
        real(wp) :: nbub, nliq, rho, alf, pres, rc, vc, r, v, dr, g, dg, dp, r3, r3v2, r3pb, drdp, dvdp, void, lo, hi, rn, tol
        real(wp) :: bad, short, bad_glb, short_glb
        logical :: active
        integer :: j, k, l, q, it

        tol = sqrt(epsilon(1._wp))
        bad = 0._wp
        short = 0._wp
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, q, it, nbub, nliq, rho, alf, pres, rc, vc, r, v, dr, g, dg, dp, r3, &
                            & r3v2, r3pb, drdp, dvdp, void, lo, hi, rn, active]', reduction='[[bad, short]]', &
                            & reductionOp='[max]', copyin='[h, tol, bub_guard]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    nbub = real(q_cons_vf(eqn_idx%n)%sf(j, k, l), wp)
                    rho = real(q_cons_vf(1)%sf(j, k, l), wp)/(1._wp - cw(j, k, l, cw_anew))
                    nliq = nbub/(1._wp - cw(j, k, l, cw_anew))
                    alf = cw(j, k, l, cw_vbase)/(1._wp - cw(j, k, l, cw_abase))
                    pres = cw(j, k, l, cw_pit)
                    r3 = 0._wp
                    r3v2 = 0._wp
                    r3pb = 0._wp
                    dvdp = 0._wp
                    ! Void fraction of the transported bubbles; the base's own, alf, can be clipped in a fast collapse
                    void = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do q = 1, nb
                        void = void + weight(q)*max(real(q_cons_vf(qbmm_idx%rs(q))%sf(j, k, l), wp)/nbub, 0._wp)**3
                    end do
                    active = 4._wp/3._wp*pi*nliq*void >= small_alf
                    $:GPU_LOOP(parallelism='[seq]')
                    do q = 1, nb
                        rc = real(q_cons_vf(qbmm_idx%rs(q))%sf(j, k, l), wp)/nbub
                        vc = real(q_cons_vf(qbmm_idx%vs(q))%sf(j, k, l), wp)/nbub
                        r = rc
                        v = vc
                        ! The base of a TR-BDF2 stage extrapolates past a collapse (little or negative radius left) or a rebound
                        rn = dirk_y(j, k, l, qbmm_idx%rs(q))/dirk_y(j, k, l, eqn_idx%n)
                        if (bub_guard .and. .not. (rc >= 0.5_wp*rn .and. h*abs(vc) <= rn)) short = 1._wp
                        ! As in the explicit solver, bubbles below small_alf are passive
                        if (active) then
                            ! Newton on r = rc + h v(r), v = vc + h acc(r, v), with difference quotients of acc. The defect rises
                            ! from -inf (gas pressure) to inf with r, so bisection brackets a root where Newton leaves (lo, hi)
                            r = bub_r(j, k, l, q)
                            dr = huge(1._wp)
                            dg = 1._wp
                            lo = 0._wp
                            hi = huge(1._wp)
                            $:GPU_LOOP(parallelism='[seq]')
                            do it = 1, bub_max_iter
                                g = f_cons_bub_defect(r, rc, vc, h, nliq, rho, pres, alf, q)
                                if (g < 0._wp) then
                                    lo = r
                                else
                                    hi = r
                                end if
                                dr = tol*r
                                dg = (f_cons_bub_defect(r + dr, rc, vc, h, nliq, rho, pres, alf, q) - g)/dr
                                dr = min(max(-g/dg, -0.5_wp*r), r)
                                if (.not. (dg > 0._wp .and. r + dr >= lo .and. r + dr <= hi)) dr = min(0.5_wp*(lo + hi), &
                                    & 2._wp*r) - r
                                r = r + dr
                                if (abs(dr) <= tol*r) exit
                            end do
                            if (.not. (abs(dr) <= tol*r .and. dg > 0._wp)) bad = 1._wp
                            bub_r(j, k, l, q) = r
                            v = (r - rc)/h
                            dp = 1.e-4_wp*max(abs(pres), Eu)
                            g = f_cons_bub_defect(r, rc, vc, h, nliq, rho, pres, alf, q)
                            drdp = -(f_cons_bub_defect(r, rc, vc, h, nliq, rho, pres + dp, alf, q) - g)/(dp*dg)
                            dvdp = dvdp + 4._wp*pi*nbub*weight(q)*r**2*drdp
                        end if
                        q_cons_vf(qbmm_idx%rs(q))%sf(j, k, l) = real(nbub*r, stp)
                        q_cons_vf(qbmm_idx%vs(q))%sf(j, k, l) = real(nbub*v, stp)
                        r3 = r3 + weight(q)*r**3
                        r3v2 = r3v2 + weight(q)*r**3*v**2
                        r3pb = r3pb + weight(q)*r**3*f_cpbw_KM(R0(q), r, v, 0._wp)
                    end do
                    void = 4._wp/3._wp*pi*nbub*r3
                    if (.not. void < 1._wp) bad = 1._wp
                    cw(j, k, l, cw_vnew) = void
                    cw(j, k, l, cw_dvdp) = min(dvdp, 0._wp)
                    p_solved(j, k, l) = real((1._wp - void)*pres, stp)
                    if (active) p_solved(j, k, l) = real((1._wp - void)*pres + void*(r3pb + rho*r3v2)/r3, stp)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        call s_mpi_allreduce_max(bad, bad_glb)
        call s_mpi_allreduce_max(short, short_glb)
        bub_short = short_glb > 0._wp
        cons_rejected = bad_glb > 0._wp .or. bub_short
        call s_populate_scalar_buffers(bc_type, p_solved_sf)
        if (any(has_pres_out)) call s_pout_ghosts()

    end subroutine s_cons_bubbles

    !> Defect (r - rc)/h - vc - h r'' of a bubble's implicit step at radius r, with the radial acceleration of the bubble model.
    !! With proj_bub_cg > 0 its inertia is that of the liquid within half the distance d to the next bubble, a = 2 r/d (Seo, Lele
    !! and Tryggvason 2010, Eq. 49): (1 - phi1) r r'' + 3/2 (1 - phi2) v^2 instead of r r'' + 3/2 v^2
    function f_cons_bub_defect(r, rc, vc, h, nbub, rho, pres, alf, q) result(g)

        $:GPU_ROUTINE(function_name='f_cons_bub_defect', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: r, rc, vc, h, nbub, rho, pres, alf
        integer, intent(in)  :: q
        real(wp)             :: g, v, a, acc

        v = (r - rc)/h
        acc = f_rddot(rho, pres, r, v, R0(q), 0._wp, 0._wp, alf, f_isentrope_exponent(gammas(1)), &
                      & f_isentrope_pressure(pi_infs(1), gammas(1)), 0._wp, 0._wp, 0._wp)
        if (proj_bub_cg > 0._wp) then
            ! The inertia left vanishes as the bubbles touch (a = 1)
            a = min(proj_bub_cg*(4._wp/3._wp*pi*nbub)**(1._wp/3._wp)*r, 0.9_wp)
            acc = (acc + 1.5_wp*(2._wp*a - 3._wp*a**3 + a**4)/(1._wp - a**3)*v**2/r)/(1._wp - 1.5_wp*(a - a**3)/(1._wp - a**3))
        end if
        g = v - vc - h*acc

    end function f_cons_bub_defect

    !> Face velocity of the stage base, y_n + dt (c1 F_1 + c2 F_2) like the cell variables
    subroutine s_cons_face_base(c1, c2)

        real(wp), intent(in) :: c1, c2
        integer              :: j, k, l

        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', copyin='[c1, c2]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            cf(j, k, l, cf_ub, ${NORM_DIR}$) = u0_face(j, k, l, ${NORM_DIR}$) + dt*(c1*dirk_uf(j, k, l, &
                               & ${NORM_DIR}$, 1) + c2*dirk_uf(j, k, l, ${NORM_DIR}$, 2))
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_cons_face_base

    !> Face velocity of the stage base less the average of its cell velocities, which the face predictor adds. Without it the
    !! average is rebuilt every step and leaves an error of O(dt dx^2) (Rhie-Chow), which caps the order in time. The excess decays
    !! over the time 1/s the flow takes to cross a cell, as its fluid leaves the face: kept for good, it grows in a steady flow and
    !! drains kinetic energy
    impure subroutine s_cons_face_excess(q_cons_vf, bc_type, pb_in, mv_in, q_T_sf, h)

        type(scalar_field), dimension(sys_size), intent(inout)                                     :: q_cons_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in)                                 :: bc_type
        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in
        type(scalar_field), intent(inout)                                                          :: q_T_sf
        real(wp), intent(in)                                                                       :: h
        real(wp)                                                                                   :: rho, s
        integer                                                                                    :: i, j, k, l, mom_idx

        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
        do i = 1, sys_size
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        q_cons_vf(i)%sf(j, k, l) = real(dirk_b(j, k, l, i), stp)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        call s_populate_variables_buffers(bc_type, q_cons_vf, pb_in, mv_in, q_T_sf)
        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, mom_idx, rho, s]', copyin='[h]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                            rho = f_cons_rho(q_cons_vf, j, k, l) + f_cons_rho(q_cons_vf, ${SF(' + 1')}$)
                            cf(j, k, l, cf_du, ${NORM_DIR}$) = cf(j, k, l, cf_ub, ${NORM_DIR}$) - real(q_cons_vf(mom_idx)%sf(j, &
                               & k, l) + q_cons_vf(mom_idx)%sf(${SF(' + 1')}$), wp)/max(rho, sgm_eps)
                            s = abs(real(q_cons_vf(eqn_idx%mom%beg)%sf(j, k, l) + q_cons_vf(eqn_idx%mom%beg)%sf(${SF(' + 1')}$), &
                                    & wp))/dx(j)
                            if (num_dims > 1) s = s + abs(real(q_cons_vf(eqn_idx%mom%beg + 1)%sf(j, k, &
                                & l) + q_cons_vf(eqn_idx%mom%beg + 1)%sf(${SF(' + 1')}$), wp))/dy(k)
                            if (num_dims > 2) s = s + abs(real(q_cons_vf(eqn_idx%mom%end)%sf(j, k, &
                                & l) + q_cons_vf(eqn_idx%mom%end)%sf(${SF(' + 1')}$), wp))/dz(l)
                            cf(j, k, l, cf_du, ${NORM_DIR}$) = cf(j, k, l, cf_du, ${NORM_DIR}$)/(1._wp + h*s/max(rho, sgm_eps))
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_cons_face_excess

    !> Derivative of the face velocity over a stage of size h, in slot
    subroutine s_cons_face_rate(h, slot)

        real(wp), intent(in) :: h
        integer, intent(in)  :: slot
        integer              :: j, k, l

        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', copyin='[h, slot]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            dirk_uf(j, k, l, ${NORM_DIR}$, slot) = (u_face(j, k, l, ${NORM_DIR}$) - cf(j, k, l, cf_ub, &
                                    & ${NORM_DIR}$))/h
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_cons_face_rate

    !> Isentropic alpha update, momentum, EOS-defect residual R and the Picard system S dp = -R/B (rows scaled by V/h^2, so the face
    !! part is the projection operator). excess > 0 while some cell's |R/Gamma| exceeds its tolerance
    subroutine s_cons_residual(q_cons_vf, h, excess)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp), intent(in) :: h
        real(wp), intent(out) :: excess
        real(wp) :: a_n, p_n, p_it, rho, ke, ke_n, div_u, div_au, v1, v2, p_adv, x1, x2, s1, s2, w1, w2, a, da, da_lin, mom_d
        real(wp) :: v, v_n, dv, dv_lin, div_vu, dvdp, share, lim, dadp_a
        real(wp) :: gam, pinf, gam_n, pinf_n, dgam, dpi, res, bpc, vol, tol_eta, tol_cell, fcap, wcap, dadp
        integer :: j, k, l, d

        tol_eta = proj_eta
        tol_cell = max(proj_cell_tol, 10._wp*epsilon(1._wp))
        dgam = mix_gam(1) - mix_gam(2)
        dpi = mix_pi(1) - mix_pi(2)
        excess = -huge(1._wp)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, d, a_n, p_n, p_it, rho, ke, ke_n, div_u, div_au, v1, v2, p_adv, x1, &
                            & x2, s1, s2, w1, w2, a, da, da_lin, mom_d, gam, pinf, gam_n, pinf_n, res, bpc, vol, fcap, wcap, &
                            & dadp, v, v_n, dv, dv_lin, div_vu, dvdp, share, lim, dadp_a]', reduction='[[excess]]', &
                            & reductionOp='[max]', copyin='[tol_eta, tol_cell, dgam, dpi]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    a_n = cw(j, k, l, cw_abase)
                    v_n = cw(j, k, l, cw_vbase)
                    p_n = cw(j, k, l, cw_pbase)
                    p_it = merge(cw(j, k, l, cw_pit), real(p_solved(j, k, l), wp), bubbles_euler)
                    rho = max(f_cons_rho(q_cons_vf, j, k, l), sgm_eps)
                    ke_n = 0._wp
                    ke = 0._wp
                    wcap = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do d = 1, num_dims
                        ke_n = ke_n + 0.5_wp*qb(j, k, l, eqn_idx%mom%beg + d - 1)**2
                        fcap = 0._wp
                        if (well_balanced_st) fcap = f_cons_capillary_force(d, j, k, l)
                        mom_d = real(q_cons_vf(eqn_idx%mom%beg + d - 1)%sf(j, k, l), wp) - h*(f_cons_div_dir(cf_pf, d, j, k, &
                                     & l) - fcap)
                        ke = ke + 0.5_wp*mom_d**2/rho
                        ! Work of the capillary force at the mean velocity of the stage, consistent with its kinetic energy
                        wcap = wcap + 0.5_wp*fcap*(real(q_cons_vf(eqn_idx%mom%beg + d - 1)%sf(j, k, l), wp) + mom_d)/rho
                    end do
                    cw(j, k, l, cw_wcap) = wcap
                    ke_n = ke_n/max(qb(j, k, l, 1) + merge(qb(j, k, l, 2), 0._wp, num_fluids > 1), sgm_eps)
                    div_u = f_cons_div(cf_u, j, k, l)
                    div_au = f_cons_div(cf_au, j, k, l)
                    v = 0._wp
                    dvdp = 0._wp
                    div_vu = 0._wp
                    if (bubbles_euler) then
                        v = cw(j, k, l, cw_vnew)
                        dvdp = cw(j, k, l, cw_dvdp)
                        div_vu = f_cons_div(cf_vu, j, k, l)
                    end if
                    ! The volumes of A and B are advected, then follow their own isentropes from the advected pressure to p_it, with
                    ! a smooth positive floor on p + pi_k, and share what the bubbles leave: a stays in (0, 1 - v) for any step
                    v1 = max(a_n - h*div_au, tiny(1._wp))
                    v2 = max(1._wp - a_n - v_n - h*(div_u - div_au - div_vu), tiny(1._wp))
                    p_adv = p_n - h*f_cons_div(cf_pu, j, k, l) + h*p_n*div_u
                    x1 = p_it + mix_pik(1)
                    x2 = p_it + mix_pik(2)
                    s1 = sqrt(x1*x1 + 4._wp*p_floor**2)
                    s2 = sqrt(x2*x2 + 4._wp*p_floor**2)
                    w1 = v1*(f_cons_hq(p_adv + mix_pik(1))/f_cons_hq(x1))**(1._wp/mix_g(1))
                    w2 = v2*(f_cons_hq(p_adv + mix_pik(2))/f_cons_hq(x2))**(1._wp/mix_g(2))
                    dadp = 1._wp/(mix_g(2)*s2)
                    dadp_a = 1._wp/(mix_g(1)*s1)
                    if (num_fluids > 1) then
                        ! Traces of gas in a liquid under tension must not open a cavity
                        lim = max(v1, real(q_cons_vf(mix_rho(1))%sf(j, k, l), wp)/rho_floor(1))
                        if (w1 > lim) dadp_a = 0._wp
                        w1 = min(w1, lim)
                        lim = max(v2, real(q_cons_vf(mix_rho(2))%sf(j, k, l), wp)/rho_floor(2))
                        if (w2 > lim) dadp = 0._wp
                        w2 = min(w2, lim)
                    end if
                    share = w1/(w1 + w2)
                    a = (1._wp - v)*share
                    dadp = a*(1._wp - share)*(dadp - dadp_a) - share*dvdp
                    cw(j, k, l, cw_anew) = a
                    da = a - a_n
                    da_lin = -h*div_au + h*a_n*div_u
                    dv = v - v_n
                    dv_lin = -h*div_vu + h*v_n*div_u
                    call s_cons_mix(a, v, gam, pinf)
                    call s_cons_mix(a_n, v_n, gam_n, pinf_n)
                    ! Total-energy balance as an EOS defect, in a cancellation-free form
                    res = gam*(p_it - p_n) + (dgam*da - mix_gam(2)*dv)*p_n + dpi*(da - da_lin) - mix_pi(2)*(dv - dv_lin) + (ke &
                               & - ke_n) + cw(j, k, l, cw_fked) + h*f_cons_div(cf_hu, j, k, l) + h*pinf_n*div_u - h*wcap
                    excess = max(excess, abs(res/gam) - tol_eta*abs(p_it - p_n) - tol_cell*(abs(p_it) + pinf/gam))
                    bpc = max(gam*p_it + pinf + p_it, 1.e-3_wp*cw(j, k, l, cw_b))
                    ! Not a solution: the mixture's squared sound speed is negative there
                    if (gam*p_it + pinf + p_it <= 0._wp) excess = max(excess, 1._wp)
                    ! max() drops a NaN
                    if (.not. res == res) excess = huge(1._wp)
                    vol = dx(j)
                    if (num_dims > 1) vol = vol*dy(k)
                    if (num_dims > 2) vol = vol*dz(l)
                    ! The compliances da/dp (Wood's) and dv/dp (the bubbles') sit on the diagonal
                    mg_lev(1)%diag(j, k, l) = vol*(gam_n + (dgam*p_it + dpi)*dadp - (mix_gam(2)*p_it + mix_pi(2))*dvdp)/(bpc*h*h)
                    p_sys_rhs(j, k, l) = -res*vol/(bpc*h*h)
                    p_guess(j, k, l) = 0._wp
                    rhostar(j, k, l) = rho
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        call s_mpi_allreduce_max(excess, res)
        excess = res
        call s_cons_rho_ghosts(q_cons_vf)

    end subroutine s_cons_residual

    !> Smooth positive floor (x + sqrt(x^2 + 4 p_floor^2))/2
    pure function f_cons_hq(x) result(q)

        $:GPU_ROUTINE(function_name='f_cons_hq', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: x
        real(wp)             :: q

        q = 0.5_wp*(abs(x) + sqrt(x*x + 4._wp*p_floor**2))
        if (x < 0._wp) q = p_floor**2/q  ! without cancellation

    end function f_cons_hq

    !> Difference of face slot c across cell (j, k, l) in direction d, over the cell width
    pure function f_cons_div_dir(c, d, j, k, l) result(div)

        $:GPU_ROUTINE(function_name='f_cons_div_dir', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: c, d, j, k, l
        real(wp)            :: div

        select case (d)
        case (1)
            div = (cf(j, k, l, c, 1) - cf(j - 1, k, l, c, 1))/dx(j)
        case (2)
            div = (cf(j, k, l, c, 2) - cf(j, k - 1, l, c, 2))/dy(k)
        case default
            div = (cf(j, k, l, c, 3) - cf(j, k, l - 1, c, 3))/dz(l)
        end select

    end function f_cons_div_dir

    !> Balanced-force CSF force on cell (j, k, l) in direction d, from the capillary jumps J of its two faces weighted as the
    !! pressure in the face pressures p_f = w p_a + (1 - w) p_b: the momentum's pressure force then vanishes wherever every face
    !! jump p_b - p_a equals J, whatever the curvature
    pure function f_cons_capillary_force(d, j, k, l) result(fc)

        $:GPU_ROUTINE(function_name='f_cons_capillary_force', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: d, j, k, l
        real(wp)            :: fc

        select case (d)
        case (1)
            fc = ((1._wp - cf(j, k, l, cf_wl, 1))*cf(j, k, l, cf_j, 1) + cf(j - 1, k, l, cf_wl, 1)*cf(j - 1, k, l, cf_j, 1))/dx(j)
        case (2)
            fc = ((1._wp - cf(j, k, l, cf_wl, 2))*cf(j, k, l, cf_j, 2) + cf(j, k - 1, l, cf_wl, 2)*cf(j, k - 1, l, cf_j, 2))/dy(k)
        case default
            fc = ((1._wp - cf(j, k, l, cf_wl, 3))*cf(j, k, l, cf_j, 3) + cf(j, k, l - 1, cf_wl, 3)*cf(j, k, l - 1, cf_j, 3))/dz(l)
        end select

    end function f_cons_capillary_force

    !> Capillary pressure jumps sigma kappa_f (alpha_b - alpha_a) of every face, from the volume fraction of the state the stage's
    !! face states come from (the predictor), so the force is second order in time
    subroutine s_cons_capillary_jumps(q_prim_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer                                             :: j, k, l, adv_idx

        call s_compute_curvature(q_prim_vf)
        adv_idx = eqn_idx%adv%beg
        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', copyin='[adv_idx]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            cf(j, k, l, cf_j, ${NORM_DIR}$) = f_capillary_jump(curv(j, k, l, 1), curv(${SF(' + 1')}$, 1), curv(j, &
                               & k, l, 2), curv(${SF(' + 1')}$, 2), real(q_prim_vf(adv_idx)%sf(j, k, l), wp), &
                               & real(q_prim_vf(adv_idx)%sf(${SF(' + 1')}$), wp))
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_cons_capillary_jumps

    !> Density of the iterate in the ghost cells, for the conductances
    subroutine s_cons_rho_ghosts(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        integer                                             :: j, k, l

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = idwbuff(3)%beg, idwbuff(3)%end
            do k = idwbuff(2)%beg, idwbuff(2)%end
                do j = idwbuff(1)%beg, idwbuff(1)%end
                    if (j < 0 .or. j > m .or. k < 0 .or. k > n .or. l < 0 .or. l > p) then
                        rhostar(j, k, l) = max(f_cons_rho(q_cons_vf, j, k, l), sgm_eps)
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_cons_rho_ghosts

    !> p_it += dp (in p_guess), its ghosts, and the new transport velocity w = uhat - h grad(p)/rho_f
    impure subroutine s_cons_update_pressure(bc_type, h)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp), intent(in)                                       :: h
        real(wp)                                                   :: pjump
        integer                                                    :: j, k, l

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    if (bubbles_euler) then
                        cw(j, k, l, cw_pit) = cw(j, k, l, cw_pit) + p_guess(j, k, l)
                        p_guess(j, k, l) = (1._wp - cw(j, k, l, cw_vnew))*p_guess(j, k, l)
                    end if
                    p_solved(j, k, l) = real(real(p_solved(j, k, l), wp) + p_guess(j, k, l), stp)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        call s_populate_scalar_buffers(bc_type, p_solved_sf)
        ! A pressure outlet's ghost holds pres_out, so its correction dp is zero there and adds nothing to the right-hand side
        if (any(has_pres_out)) call s_pout_ghosts()

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, pjump]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            pjump = 0._wp
                            if (well_balanced_st) pjump = cf(j, k, l, cf_j, ${NORM_DIR}$)
                            u_face(j, k, l, ${NORM_DIR}$) = cf(j, k, l, cf_uh, ${NORM_DIR}$) - f_face_dvel_p(rhostar(j, k, l), &
                                   & rhostar(${SF(' + 1')}$), 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), real(p_solved(j, &
                                   & k, l), wp), real(p_solved(${SF(' + 1')}$), wp) - pjump, h)
                            if (f_wall_face(f_face_bc(${NORM_DIR}$, j, k, l))) u_face(j, k, l, ${NORM_DIR}$) = 0._wp
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_cons_update_pressure

    !> Final state with the formulas of the last residual: momentum, total energy, alpha; the next step transports with U
    subroutine s_cons_finish(q_cons_vf, h)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(in)                                   :: h
        real(wp)                                               :: a, v, div_e, fcap
        integer                                                :: j, k, l, d

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, d, a, v, div_e, fcap]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    $:GPU_LOOP(parallelism='[seq]')
                    do d = 1, num_dims
                        fcap = 0._wp
                        if (well_balanced_st) fcap = f_cons_capillary_force(d, j, k, l)
                        q_cons_vf(eqn_idx%mom%beg + d - 1)%sf(j, k, l) = real(real(q_cons_vf(eqn_idx%mom%beg + d - 1)%sf(j, k, &
                                  & l), wp) - h*(f_cons_div_dir(cf_pf, d, j, k, l) - fcap), stp)
                    end do
                    ! Energy flux (H + Pi(a_up, v_up)) U, with Pi(a_up, v_up) U = Pi_B U + (Pi_A - Pi_B) a_up U - Pi_B v_up U
                    div_e = f_cons_div(cf_hu, j, k, l) + mix_pi(2)*f_cons_div(cf_u, j, k, &
                                       & l) + (mix_pi(1) - mix_pi(2))*f_cons_div(cf_au, j, k, l)
                    v = 0._wp
                    if (bubbles_euler) then
                        v = cw(j, k, l, cw_vnew)
                        div_e = div_e - mix_pi(2)*f_cons_div(cf_vu, j, k, l)
                    end if
                    q_cons_vf(eqn_idx%E)%sf(j, k, l) = real(qb(j, k, l, eqn_idx%E) - cw(j, k, l, cw_fked) - h*div_e + h*cw(j, k, &
                              & l, cw_wcap), stp)
                    a = cw(j, k, l, cw_anew)
                    call s_cons_clip(a, v)
                    $:GPU_LOOP(parallelism='[seq]')
                    do d = eqn_idx%adv%beg, eqn_idx%adv%end
                        q_cons_vf(d)%sf(j, k, l) = real(f_cons_alpha(d, a, v), stp)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        #:for NORM_DIR in [1, 2, 3]
            if (num_dims >= ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            u_face(j, k, l, ${NORM_DIR}$) = cf(j, k, l, cf_u, ${NORM_DIR}$)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_cons_finish

    !> TR-BDF2 (proj_cons_order = 2): keep y_n and, on the first step, F(y_n) from a backward-Euler stage of 1e-3 dt (a full-size
    !! one would damp an oscillation once by (w dt)^2/2)
    impure subroutine s_cons_dirk_begin(q_cons_vf, bc_type, pb_in, mv_in, q_T_sf)

        type(scalar_field), dimension(sys_size), intent(inout)                                     :: q_cons_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in)                                 :: bc_type
        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in
        type(scalar_field), intent(inout)                                                          :: q_T_sf
        integer                                                                                    :: i, j, k, l
        logical                                                                                    :: converged

        proj_pcg_iters = 0
        proj_pcg_res = 0._wp
        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
        do i = 1, sys_size
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        dirk_y(j, k, l, i) = real(q_cons_vf(i)%sf(j, k, l), wp)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
        do i = 1, num_dims
            do l = idwbuff(3)%beg, idwbuff(3)%end
                do k = idwbuff(2)%beg, idwbuff(2)%end
                    do j = idwbuff(1)%beg, idwbuff(1)%end
                        u0_face(j, k, l, i) = u_face(j, k, l, i)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        if (proj_cons_order == 2 .and. .not. dirk_started) then
            call s_cons_dirk_base(q_cons_vf, 0._wp, 0._wp, 0._wp, 0)
            call s_cons_dirk_stage(q_cons_vf, bc_type, pb_in, mv_in, q_T_sf, 1.e-3_wp*dt, 1, converged)
            if (cons_rejected) call s_mpi_abort('proj_cons: transport CFL above 1 in the starting stage')
            dirk_started = .true.
        end if

    end subroutine s_cons_dirk_begin

    !> Stage base B = y_n + dt (c1 F_1 + c2 F_2), alpha clipped into (0, 1). q_cons_vf gets the state the stage's face states are
    !! reconstructed from: B, or with pred > 0 the predictor B + h F_pred (a cell whose predictor leaves the admissible set keeps
    !! B). Velocity and pressure must be predicted too: at those of B, any upwind reconstruction is unstable above Mach 0.03 or so.
    !! Their change is limited to pred_max of the sound speed and modulus: at a strong shock it could drive a trace mass negative.
    !! The void fraction of B is combined like the energy only so that the pressure can be read off that energy (its own n and R
    !! give another void fraction, and in a stiff liquid a pressure far off); the stage ends with that of its n and R
    subroutine s_cons_dirk_base(q_cons_vf, c1, c2, h, pred)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(in)                                   :: c1, c2, h
        integer, intent(in)                                    :: pred
        real(wp), parameter                                    :: pred_max = 0.03_wp
        real(wp)                                               :: rho, ke, gam, pinf, pres, a, v, r1, r2, rc2, dv2, p_new, th
        integer                                                :: i, j, k, l
        logical                                                :: ok

        if (carry_uf) call s_cons_face_base(c1, c2)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, rho, ke, gam, pinf, pres, a, v, r1, r2, rc2, dv2, p_new, th, ok]', &
                            & copyin='[c1, c2, h, pred]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, sys_size
                        dirk_b(j, k, l, i) = dirk_y(j, k, l, i) + dt*(c1*dirk_f(j, k, l, i, 1) + c2*dirk_f(j, k, l, i, 2))
                    end do
                    a = 0._wp
                    v = 0._wp
                    if (num_fluids > 1) a = dirk_b(j, k, l, a_idx)
                    if (bubbles_euler) v = dirk_b(j, k, l, eqn_idx%alf)
                    call s_cons_clip(a, v)
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = eqn_idx%adv%beg, eqn_idx%adv%end
                        dirk_b(j, k, l, i) = f_cons_alpha(i, a, v)
                    end do
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, sys_size
                        q_cons_vf(i)%sf(j, k, l) = real(dirk_b(j, k, l, i), stp)
                    end do
                    if (pred > 0) then
                        rho = max(dirk_b(j, k, l, 1) + merge(dirk_b(j, k, l, 2), 0._wp, num_fluids > 1), sgm_eps)
                        ke = 0._wp
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = eqn_idx%mom%beg, eqn_idx%mom%end
                            ke = ke + 0.5_wp*dirk_b(j, k, l, i)**2/rho
                        end do
                        call s_cons_mix(a, v, gam, pinf)
                        pres = (dirk_b(j, k, l, eqn_idx%E) - ke - pinf)/gam
                        rc2 = max(gam*pres + pinf + pres, 0._wp)/gam
                        r1 = dirk_b(j, k, l, 1) + h*dirk_f(j, k, l, 1, pred)
                        r2 = 0._wp
                        if (num_fluids > 1) r2 = dirk_b(j, k, l, 2) + h*dirk_f(j, k, l, 2, pred)
                        ok = r1 >= 0._wp .and. r2 >= 0._wp
                        if (bubbles_euler) then
                            ! Bubbles too fast for the step keep B
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, nb
                                ok = ok .and. abs(h*dirk_f(j, k, l, qbmm_idx%rs(i), pred)) <= 0.5_wp*dirk_b(j, k, l, qbmm_idx%rs(i))
                            end do
                            ok = ok .and. abs(h*dirk_f(j, k, l, eqn_idx%n, pred)) <= 0.5_wp*dirk_b(j, k, l, eqn_idx%n)
                            v = v + h*dirk_f(j, k, l, eqn_idx%alf, pred)
                            ok = ok .and. v > 0._wp
                        end if
                        if (num_fluids > 1) then
                            a = a + h*dirk_f(j, k, l, a_idx, pred)
                            ok = ok .and. a > 0._wp
                        end if
                        ok = ok .and. a + v < 1._wp
                        if (ok) then
                            q_cons_vf(1)%sf(j, k, l) = real(r1, stp)
                            if (num_fluids > 1) q_cons_vf(2)%sf(j, k, l) = real(r2, stp)
                            if (bubbles_euler) then
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%bub%beg, eqn_idx%n
                                    q_cons_vf(i)%sf(j, k, l) = real(dirk_b(j, k, l, i) + h*dirk_f(j, k, l, i, pred), stp)
                                end do
                            end if
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = eqn_idx%adv%beg, eqn_idx%adv%end
                                q_cons_vf(i)%sf(j, k, l) = real(f_cons_alpha(i, a, v), stp)
                            end do
                            call s_cons_mix(a, v, gam, pinf)
                            ke = 0._wp
                            dv2 = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = eqn_idx%mom%beg, eqn_idx%mom%end
                                p_new = dirk_b(j, k, l, i) + h*dirk_f(j, k, l, i, pred)
                                ke = ke + 0.5_wp*p_new**2/max(r1 + r2, sgm_eps)
                                dv2 = dv2 + (p_new/max(r1 + r2, sgm_eps) - dirk_b(j, k, l, i)/rho)**2
                            end do
                            p_new = (dirk_b(j, k, l, eqn_idx%E) + h*dirk_f(j, k, l, eqn_idx%E, pred) - ke - pinf)/gam
                            th = min(1._wp, pred_max*sqrt(rc2/max(rho*dv2, sgm_eps)), pred_max*rc2/max(abs(p_new - pres), sgm_eps))
                            pres = pres + th*(p_new - pres)
                            ke = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = eqn_idx%mom%beg, eqn_idx%mom%end
                                q_cons_vf(i)%sf(j, k, l) = real(th*(dirk_b(j, k, l, i) + h*dirk_f(j, k, l, i, &
                                          & pred)) + (1._wp - th)*dirk_b(j, k, l, i)*(r1 + r2)/rho, stp)
                                ke = ke + 0.5_wp*real(q_cons_vf(i)%sf(j, k, l), wp)**2/max(r1 + r2, sgm_eps)
                            end do
                            q_cons_vf(eqn_idx%E)%sf(j, k, l) = real(gam*pres + pinf + ke, stp)
                        end if
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_cons_dirk_base

    !> One implicit stage from the base B: a backward-Euler step of size h, then its derivative F_slot = (Y - B)/h
    impure subroutine s_cons_dirk_stage(q_cons_vf, bc_type, pb_in, mv_in, q_T_sf, h, slot, converged)

        type(scalar_field), dimension(sys_size), intent(inout)                                     :: q_cons_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in)                                 :: bc_type
        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in
        type(scalar_field), intent(inout)                                                          :: q_T_sf
        real(wp), intent(in)                                                                       :: h
        integer, intent(in)                                                                        :: slot
        logical, intent(out)                                                                       :: converged
        integer                                                                                    :: i, j, k, l

        if (carry_uf) call s_cons_face_excess(q_cons_vf, bc_type, pb_in, mv_in, q_T_sf, h)

        ! The explicit sources (viscous and capillary-stress fluxes, see s_cons_keep_source) join the stage's base

        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]', copyin='[h]')
        do i = 1, sys_size
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        if (i >= eqn_idx%mom%beg .and. i <= eqn_idx%E) then
                            q_cons_vf(i)%sf(j, k, l) = real(dirk_b(j, k, l, i) + h*src(j, k, l, i), stp)
                        else
                            q_cons_vf(i)%sf(j, k, l) = real(dirk_b(j, k, l, i), stp)
                        end if
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        call s_populate_variables_buffers(bc_type, q_cons_vf, pb_in, mv_in, q_T_sf)
        call s_cons_stage(q_cons_vf, bc_type, pb_in, mv_in, q_T_sf, h, converged)
        if (carry_uf) call s_cons_face_rate(h, slot)

        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]', copyin='[h, slot]')
        do i = 1, sys_size
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        dirk_f(j, k, l, i, slot) = (real(q_cons_vf(i)%sf(j, k, l), wp) - dirk_b(j, k, l, i))/h
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_cons_dirk_stage

    !> Keep the explicit sources of the last right-hand side: the momenta and total energy, the rest being zero or redone in the
    !! stage (the colour function's c div(u) term)
    subroutine s_cons_keep_source(rhs_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: rhs_vf
        integer                                             :: i, j, k, l

        if (.not. (viscous .or. surface_tension)) return
        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
        do i = eqn_idx%mom%beg, eqn_idx%E
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        src(j, k, l, i) = real(rhs_vf(i)%sf(j, k, l), wp)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_cons_keep_source

    !> Accept the step: the derivative of its last stage, in slot 3, is F_1 of the next step
    subroutine s_cons_dirk_accept()

        integer :: i, j, k, l

        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
        do i = 1, sys_size
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        dirk_f(j, k, l, i, 1) = dirk_f(j, k, l, i, 3)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        if (carry_uf) then
            $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
            do i = 1, num_dims
                do l = lbound(dirk_uf, 3), p
                    do k = lbound(dirk_uf, 2), n
                        do j = -1, m
                            dirk_uf(j, k, l, i, 1) = dirk_uf(j, k, l, i, 3)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

    end subroutine s_cons_dirk_accept

    !> Back to y_n and the face velocity of the step's start, to retake the step
    subroutine s_cons_dirk_restore(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        integer                                                :: i, j, k, l

        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
        do i = 1, sys_size
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        q_cons_vf(i)%sf(j, k, l) = real(dirk_y(j, k, l, i), stp)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
        do i = 1, num_dims
            do l = idwbuff(3)%beg, idwbuff(3)%end
                do k = idwbuff(2)%beg, idwbuff(2)%end
                    do j = idwbuff(1)%beg, idwbuff(1)%end
                        u_face(j, k, l, i) = u0_face(j, k, l, i)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_cons_dirk_restore

    !> Deallocates the projection's arrays and the multigrid
    impure subroutine s_finalize_projection_module()

        if (proj_cons .and. proj_cons_order == 2 .and. proc_rank == 0) print '(A,I0)', &
            & 'proj_cons: TR-BDF2 steps retaken with backward Euler: ', proj_cons_fallbacks
        if (proj_cons_retakes > 0 .and. proc_rank == 0) print '(A,I0)', 'proj_cons: steps retaken with half the dt or less: ', &
            & proj_cons_retakes
        $:GPU_EXIT_DATA(detach='[p_solved_sf(1)%sf]')
        @:DEALLOCATE(u_face, u0_face, divu_face, p_rate, p_stage, p_step0, face_flux, rhostar, p_sys_rhs, p_guess)
        @:DEALLOCATE(p_solved, curv, grad_alpha, bc_face_x, bc_face_y, bc_face_z)
        if (proj_cons) then
            @:DEALLOCATE(fq, cf, qb, cw, fq_var, src, dirk_y, dirk_b, dirk_f)
            if (bubbles_euler) then
                @:DEALLOCATE(bub_r)
            end if
            if (carry_uf) then
                @:DEALLOCATE(dirk_uf)
            end if
            if (proj_shock_diss > 0._wp) then
                $:GPU_EXIT_DATA(detach='[v_line_sf(1)%sf]')
                @:DEALLOCATE(v_line, line)
            end if
        end if
        call s_finalize_multigrid_module()

    end subroutine s_finalize_projection_module

end module m_projection
