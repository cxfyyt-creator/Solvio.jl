using LinearAlgebra
using Printf
using ForwardDiff

const M_WATER   = 0.018016   # kg/mol
const A_DH      = 0.5092     # Davies A parameter at 25°C
const LOGK_AQ   = 2.30       # Ca2+ + SO4^2- = CaSO4(aq)
const LOGK_GYP  = -4.58      # CaSO4:2H2O = Ca2+ + SO4^2- + 2H2O
const LOGK_ANH  = -4.36      # CaSO4 = Ca2+ + SO4^2-
const NCP_SCALE = 1.0        # Phase amount scaling factor s

_val(x::Real) = float(x)
_val(x::ForwardDiff.Dual) = _val(ForwardDiff.value(x))

@inline function phi_fb(a, b)
    va, vb = _val(a), _val(b)
    if va == 0.0 && vb == 0.0
        return -a - b
    end
    return sqrt(a * a + b * b) - a - b
end

function evaluate_state(x::AbstractVector, u::AbstractVector)
    l_Ca, l_SO4, I, l_W, n_Gyp, n_Anh = x
    W = 10.0^l_W
    sI = sqrt(I)
    lg2 = -4.0 * A_DH * (sI / (1.0 + sI) - 0.3 * I)

    m_Ca    = 10.0^(l_Ca  - lg2)
    m_SO4   = 10.0^(l_SO4 - lg2)
    m_CaSO4 = 10.0^(LOGK_AQ + l_Ca + l_SO4)

    aw = 1.0 - 0.017 * (m_Ca + m_SO4 + m_CaSO4)
    si_Gyp = l_Ca + l_SO4 + 2.0 * log10(aw) - LOGK_GYP
    si_Anh = l_Ca + l_SO4 - LOGK_ANH

    return (; W, m_Ca, m_SO4, m_CaSO4, aw, si_Gyp, si_Anh, n_Gyp, n_Anh)
end

function residual(x::AbstractVector, u::AbstractVector)
    b_Ca, b_S, b_O = u
    st = evaluate_state(x, u)
    I = x[3]

    F1 = st.W * (st.m_Ca + st.m_CaSO4) + st.n_Gyp + st.n_Anh - b_Ca
    F2 = st.W * (st.m_SO4 + st.m_CaSO4) + st.n_Gyp + st.n_Anh - b_S
    F3 = I - 2.0 * (st.m_Ca + st.m_SO4)
    F4 = st.W * (1.0 / M_WATER + 4.0 * st.m_SO4 + 4.0 * st.m_CaSO4) +
         6.0 * st.n_Gyp + 4.0 * st.n_Anh - b_O
    F5 = phi_fb(NCP_SCALE * st.n_Gyp, -st.si_Gyp)
    F6 = phi_fb(NCP_SCALE * st.n_Anh, -st.si_Anh)

    return [F1, F2, F3, F4, F5, F6]
end

function _domain_valid(xv::AbstractVector{Float64})
    xv[3] <= 1e-12 && return false
    sI = sqrt(xv[3])
    lg2 = -4.0 * A_DH * (sI / (1.0 + sI) - 0.3 * xv[3])
    m_sum = 10.0^(xv[1] - lg2) + 10.0^(xv[2] - lg2) + 10.0^(LOGK_AQ + xv[1] + xv[2])
    aw = 1.0 - 0.017 * m_sum
    return isfinite(aw) && aw > 0.1
end

function solve_lma_ncp(u::AbstractVector;
                       x0 = [-2.0, -2.0, 0.04, 0.0, 0.5, 0.5],
                       tol = 1e-12, max_iter = 50)
    T = promote_type(eltype(u), Float64)
    x = T.(x0)
    iters = 0

    for k in 1:max_iter
        iters = k
        r = residual(x, u)
        rnorm = maximum(abs ∘ _val, r)
        rnorm < tol && return (; x, converged = true, iters, rnorm)

        J = ForwardDiff.jacobian(z -> residual(z, u), x)
        dx = J \ (-r)

        dx_v = _val.(dx)
        step_scale = 1.0
        for idx in (1, 2)
            abs(dx_v[idx]) > 2.0 && (step_scale = min(step_scale, 2.0 / abs(dx_v[idx])))
        end
        abs(dx_v[4]) > 0.5 && (step_scale = min(step_scale, 0.5 / abs(dx_v[4])))
        dx = step_scale * dx

        r0_l2 = norm(_val.(r))
        α = 1.0
        for _ in 1:15
            xt = x + α * dx
            xt_v = _val.(xt)
            if _domain_valid(xt_v)
                rt = residual(xt, u)
                if all(isfinite ∘ _val, rt) && norm(_val.(rt)) < r0_l2
                    x = xt
                    break
                end
            end
            α *= 0.5
            if α < 2.0^-14
                x = x + α * dx
            end
        end
    end

    r = residual(x, u)
    return (; x, converged = false, iters, rnorm = maximum(abs ∘ _val, r))
end

function implicit_sensitivity(x_star::Vector{Float64}, u::Vector{Float64};
                              deg_tol = 1e-7, act_tol = 1e-9)
    Fx = ForwardDiff.jacobian(z -> residual(z, u), x_star)
    Fu = ForwardDiff.jacobian(v -> residual(x_star, v), u)
    st = evaluate_state(x_star, u)

    phase_names = (:Gypsum, :Anhydrite)
    pairs = ((NCP_SCALE * st.n_Gyp, -st.si_Gyp),
             (NCP_SCALE * st.n_Anh, -st.si_Anh))
    statuses = Dict{Symbol, Symbol}()
    degenerate = false
    for (name, (a, b)) in zip(phase_names, pairs)
        if abs(a) <= deg_tol && abs(b) <= deg_tol
            statuses[name] = :degenerate_boundary
            degenerate = true
        elseif a > deg_tol && abs(b) <= act_tol
            statuses[name] = :active
        elseif abs(a) <= act_tol && b > deg_tol
            statuses[name] = :inactive
        else
            statuses[name] = :unclassified
            degenerate = true
        end
    end

    kappa = cond(Fx)
    smooth = !degenerate && isfinite(kappa) && kappa < 1e12
    dx_du = smooth ? (lu(Fx) \ (-Fu)) : fill(NaN, length(x_star), length(u))

    return (; dx_du, smooth, kappa, phase_status = statuses)
end

println("=== 实验 1：案例 01（1 kg 水 + 1 mol 石膏 + 1 mol 硬石膏，25°C） ===")
u_case01 = [2.0, 2.0, 1.0 / M_WATER + 6.0 * 1.0 + 4.0 * 1.0]
sol = solve_lma_ncp(u_case01)
st  = evaluate_state(sol.x, u_case01)
@printf("收敛: %s | 迭代次数: %d | 最大残差: %.3e\n", sol.converged, sol.iters, sol.rnorm)
@printf("水质量 W        = %.6f kg   (PHREEQC 参考约 0.964491 kg)\n", st.W)
@printf("石膏剩余量      = %.6f mol  (PHREEQC 参考约 1.985489 mol) | SI = %.3e\n", st.n_Gyp, st.si_Gyp)
@printf("硬石膏剩余量    = %.6e mol  (严格归零)                    | SI = %.4f\n", st.n_Anh, st.si_Anh)
@printf("总溶钙 molality = %.6f mol/kgw | 离子强度 I = %.6f\n\n", st.m_Ca + st.m_CaSO4, sol.x[3])

println("=== 实验 2：隐式微分 vs. ForwardDiff 穿透循环 vs. 中心有限差分 ===")
sen = implicit_sensitivity(sol.x, u_case01)
J_ad_loop = ForwardDiff.jacobian(v -> solve_lma_ncp(v).x, u_case01)

h = 1e-6
J_fd = zeros(6, 3)
for j in 1:3
    up = copy(u_case01); up[j] += h
    um = copy(u_case01); um[j] -= h
    J_fd[:, j] = (solve_lma_ncp(up).x - solve_lma_ncp(um).x) / (2h)
end

@printf("可微性证书: smooth=%s | cond(Fx)=%.2e | 相状态=%s\n",
        sen.smooth, sen.kappa, string(sen.phase_status))
@printf("最大误差 |隐式微分 - AD穿透|: %.3e\n", maximum(abs, sen.dx_du - J_ad_loop))
@printf("最大误差 |隐式微分 - 有限差分|: %.3e\n", maximum(abs, sen.dx_du - J_fd))

for _ in 1:5
    implicit_sensitivity(sol.x, u_case01)
    ForwardDiff.jacobian(v -> solve_lma_ncp(v).x, u_case01)
end
N_bench = 500
t_imp = @elapsed for _ in 1:N_bench
    implicit_sensitivity(sol.x, u_case01)
end
t_ad  = @elapsed for _ in 1:N_bench
    ForwardDiff.jacobian(v -> solve_lma_ncp(v).x, u_case01)
end
@printf("隐式微分平均耗时: %6.2f μs | AD穿透循环平均耗时: %6.2f μs | 加速比: %.1fx\n\n",
        1e6 * t_imp / N_bench, 1e6 * t_ad / N_bench, t_ad / t_imp)

println("=== 实验 3：扫描石膏耗尽临界点（1 kg 纯水 + c mol 石膏） ===")
println("理论解析解：欠饱和区 dW/dc = +0.036032 kg/mol；过饱和区 dW/dc = 0.000000 kg/mol")
for c in (0.005, 0.015, 0.01585, 0.0165, 0.05)
    u_c = [c, c, 1.0 / M_WATER + 6.0 * c]
    s_c = solve_lma_ncp(u_c; x0 = [-2.2, -2.2, 0.03, 0.0, max(c - 0.015, 0.0), 0.0])
    st_c = evaluate_state(s_c.x, u_c)
    sen_c = implicit_sensitivity(s_c.x, u_c; deg_tol = 5e-4)
    dW_dc = sen_c.smooth ? st_c.W * log(10.0) * dot(sen_c.dx_du[4, :], [1.0, 1.0, 6.0]) : NaN
    @printf("c=%.5f | n_Gyp=%.5e | SI_Gyp=%+.3e | 状态=%-19s | dW/dc=%+.6f\n",
            c, st_c.n_Gyp, st_c.si_Gyp, string(sen_c.phase_status[:Gypsum]), dW_dc)
end
