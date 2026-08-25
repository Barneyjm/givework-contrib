# Certified enumeration of inscribed squares for a trig-polynomial curve.
# gamma(t) = sum over Fourier data; we solve conditions (A),(B) in z_j = exp(i t_j)
# on the unit circle and CERTIFY the solutions with HomotopyContinuation.jl.
#
# AUTHORED WITHOUT EXECUTION. Run with: julia certify_hc.jl
# Requires: HomotopyContinuation.jl.
#
# Model the unit-circle constraint by real variables: z_j = p_j + i q_j, p_j^2+q_j^2=1.
# gamma(t_j) = sum_k c_k z_j^k  (c_k complex constants). Split (A),(B) into real/imag.

using HomotopyContinuation

# ---- Curve data: complex Fourier coefficients c[k] for k = -N..N (as a Dict) ----
# Example: ellipse a cos t + i b sin t has c_1=(a+b)/2 (of the C-valued curve? no):
# For gamma = a cos t + i b sin t: c_1 = (a - b)/2 + ... use general below.
function curve_coeffs(N, cdict)
    return cdict
end

# Build gamma(z) = sum_k c_k z^k using p,q with z=p+iq (complex arithmetic on Variables).
function gamma_expr(p, q, N, cdict)
    z = p + im*q
    g = 0.0 + 0.0im
    for k in -N:N
        c = get(cdict, k, 0.0+0.0im)
        g += c * z^k    # negative powers: z^{-1} = conj(z) on |z|=1; enforce via p^2+q^2=1
    end
    return g
end

function build_and_solve(N, cdict)
    @var p[1:4] q[1:4]
    eqs = Expression[]
    # unit circle constraints
    for j in 1:4
        push!(eqs, p[j]^2 + q[j]^2 - 1)
    end
    # to avoid literal negative powers, substitute z^{-1} -> (p - i q) on the circle:
    gam(j) = begin
        g = 0.0 + 0.0im
        for k in -N:N
            c = get(cdict, k, 0.0+0.0im)
            if k >= 0
                z = p[j] + im*q[j]; g += c * z^k
            else
                zinv = p[j] - im*q[j]; g += c * zinv^(-k)
            end
        end
        g
    end
    g1,g2,g3,g4 = gam(1),gam(2),gam(3),gam(4)
    A = g1 + g3 - g2 - g4
    B = (g3 - g1) - im*(g4 - g2)
    push!(eqs, real(A)); push!(eqs, imag(A))
    push!(eqs, real(B)); push!(eqs, imag(B))
    # 8 real vars (p,q), 4 circle + 4 square = 8 equations -> 0-dimensional.
    F = System(eqs; variables = [p; q])
    result = solve(F)
    real_sols = real_solutions(result)
    cert = certify(F, real_sols)
    println("real solutions (pre-filter): ", length(real_sols))
    println("certified distinct real: ", ndistinct_certified(cert))
    # Caller must still filter: distinct t_j (p_i,q_i all different), non-degenerate side,
    # and embeddedness of gamma. Then |gamma3-gamma1|/sqrt(2) is the square side.
    return real_sols, cert
end

# Demo: gamma = a cos t + i b sin t = ((a - b)/2) e^{-it} + ((a + b)/2) e^{it}? Check:
# a cos t = (a/2)(e^{it}+e^{-it}); i b sin t = (b/2)(e^{it}-e^{-it}).
# => c_1 = (a+b)/2, c_{-1} = (a-b)/2.  (complex-valued curve, no conj symmetry)
let
    a = 1.5; b = 1.0
    cdict = Dict(1 => (a+b)/2 + 0im, -1 => (a-b)/2 + 0im)
    build_and_solve(1, cdict)
    println("predicted central-square side = ", 2a*b/sqrt(a^2+b^2))
end
