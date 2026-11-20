######################## Métodos de Splitting #########################################################################

struct Solver{T<:Real}
    m_vec::Vector{Int}
    weights::Vector{T}

    function Solver(m_vec::Vector{Int}, weights::Vector{T}) where T<:Real
        if length(m_vec) != length(weights)
            throw(ArgumentError("m_vec and weights must have same length"))
        end
        if !isapprox(sum(weights), one(T)/2; atol=√eps(T))
            throw(ArgumentError("Sum of weights must be 0.5"))
        end
        new{T}(m_vec, weights)
    end
end



const metodo_4 = Solver(Int[1,2], Float64[-1/6, 2/3])

const metodo_6 = Solver(Int[1,2,3], Float64[1/48, -8/15, 81/80])

const metodo_8 = Solver(Int[1,2,3,4], Float64[-1/720, 8/45, -729/560, 512/315])

const metodo_12 = Solver(Int[1,2,3,4,5,6], Float64[-1/604800, 4/945, -2187/8960, 32768/14175, -9765625/1596672, 8748/1925])

######################## Operador lineal ##############################################################################

function Lambda(t)
    return ComplexF64[exp(t * (λ^2 + μ^2)) for λ in 1:dim, μ in 1:dim]
end

function create_parameters(met::Solver, h)
    
    Linear = Vector{Matrix{ComplexF64}}(undef, length(met.m_vec))
    NonLinear = Vector{Float64}(undef, length(met.m_vec))

    for i in eachindex(met.m_vec)
        τ = h / met.m_vec[i]
        Linear[i] = Lambda(τ)   # matriz ya lista
        NonLinear[i] = τ
    end

    return Parameters(Linear, NonLinear)
end

######################## Operador lineal ##############################################################################

function linear(u_input::Matrix{ComplexF64}, u_output::Matrix{ComplexF64}, param::Matrix{ComplexF64})
    dst2D_I!(u_input, u_output)
    broadcast!(*, u_output, param, u_output)
    dst2D_I!(u_output, u_output)
    return nothing
end

function nonlinear(u_input::Matrix{ComplexF64}, u_output::Matrix{ComplexF64}, param::Real)
    tid = Threads.threadid()
    buf = N_BUFFERS[tid]
    Phi_function!(u_input, buf.w)
    buf.exp_phi .= param .* buf.w
    broadcast!(exp, buf.exp_phi, buf.exp_phi)
    broadcast!(*, u_output, buf.exp_phi, u_input)
    return nothing
end

function apply_solver!(u_in, u_out, met::Solver, params::Parameters)

    fill!(u_out, 0)

    for i in eachindex(met.m_vec)

        m  = met.m_vec[i]
        w  = met.weights[i]
        L  = params.Linear[i]
        τ  = params.NonLinear[i]

        # ---- LN branch ----
        copyto!(buf_LN, u_in)

        for _ in 1:m
            linear(buf_LN, buf_LN, L)
            nonlinear(buf_LN, buf_LN, τ)
        end

        # ---- NL branch ----
        copyto!(buf_NL, u_in)

        for _ in 1:m
            nonlinear(buf_NL, buf_NL, τ)
            linear(buf_NL, buf_NL, L)
        end

        # accumulate
        @. u_out += w * buf_LN
        @. u_out += w * buf_NL

    end

    return nothing
end
