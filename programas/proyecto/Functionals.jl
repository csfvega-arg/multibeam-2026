######################## Power ########################################################################################

function Power(u::Matrix{ComplexF64})
    return 0.5 * delta^2 * sum(abs2, u)
end

using LoopVectorization


function powers(u::AbstractArray{<:Complex,3})
    P = [0.5 * sum(abs2, s) for s in eachslice(u, dims=3)]
    return P
end

######################## Funcional Φ ##################################################################################
function Phi_function!(u::Matrix{ComplexF64}, phi::Matrix{Float64})

    tid = Threads.threadid()
    buf = PHI_BUFFERS[tid]

    broadcast!(abs2, buf, u)
    dst2D_I!(buf, buf)

    broadcast!(*, buf, G, buf)
    dst2D_I!(buf, phi)

    return nothing
end

function Phi2!(u::AbstractArray{ComplexF64,3}, phi::Matrix{Float64})

    tid = Threads.threadid()
    buf = PHI_BUFFERS[tid]
    #= n = size(u, 3)
    @views begin
        @. phi = abs2(u[:,:,1])
        for k in 2:n
            @. phi += abs2(u[:,:,k])
        end
    end =#

    phi .= 0
    @views for uk in eachslice(u, dims=3)
        @. phi += abs2(uk)
    end

    dst2D_I!(phi, phi)

    @inbounds @simd for i in eachindex(phi)
    phi[i] *= G[i]
    end

    dst2D_I!(phi, phi)

    return nothing
end

# Multi-Beam version
function Phi_function!(u::Vector{Matrix{ComplexF64}}, phi::Matrix{Float64})

    tid = Threads.threadid()
    buf = PHI_BUFFERS_BEAM[tid]

    for i in eachindex(phi)
        phi[i] = 0.0
    end
    
    for j in 1:length(u)
        Phi_function!(u[j], buf)
        broadcast!(+, phi, buf, phi)
    end

    return nothing
end

######################## Gradient ####################################################################################
function Grad_2(u::Matrix{ComplexF64})

    tid = Threads.threadid()
    buf = GRAD_BUFFERS[tid]

    dst2D_I!(u, buf.dst_u)
    broadcast!(abs2, buf.w, buf.dst_u)
    broadcast!(.*, buf.w, buf.w, Laplace)

    return delta^2 * theta^2 * sum(buf.w)
end

######################## Hamiltonian ##################################################################################
function H(u::Matrix{ComplexF64})

    tid = Threads.threadid()
    buf = H_BUFFERS[tid]

    Phi_function!(u, buf.phi)                   # ϕ = Φ(u)
    @. buf.w = abs2(u) * buf.phi
    phi_u2 = sum(buf.w)

    dst2D_I!(u, buf.dst_u)
    broadcast!(abs2, buf.w, buf.dst_u)
    broadcast!(.*, buf.w, buf.w, Laplace)
    grad_u2 = sum(buf.w)

    return c1_E * grad_u2 - 0.5 * c2_E * phi_u2
end

######################## Funcional E #################################################################################
function E(u::Matrix{ComplexF64}, phi::Matrix{Float64})

    tid = Threads.threadid()
    buf = E_BUFFERS[tid]

    @. buf.w = abs2(u) * phi
    phi_u2 = sum(buf.w)

    dst2D_I!(u, buf.dst_u)
    broadcast!(abs2, buf.w, buf.dst_u)
    broadcast!(.*, buf.w, buf.w, Laplace)
    grad_u2 = sum(buf.w)

    return c1_E * grad_u2 - c2_E * phi_u2
end

######################## Funcional I ##################################################################################
function I(phi::Matrix{Float64})

    tid = Threads.threadid()
    buf = I_BUFFERS[tid]

    dst2D_I!(phi, buf.dst_phi)
    broadcast!(abs2, buf.w, buf.dst_phi)
    broadcast!(.*, buf.w, buf.w, Laplace)
    grad_phi2 = sum(buf.w)

    @. buf.w = phi^2
    phi2 = sum(buf.w)

    return c1_I * grad_phi2 + c2_I * phi2
    #return grad_phi2
end

######################## Funcional J ##################################################################################
function J(u::Matrix{ComplexF64}, phi::Matrix{Float64})
    return E(u, phi) + I(phi)
end


######################## Matriz Lambda ################################################################################

function Exp_Laplace(t::Float64, Lambda::Diagonal{ComplexF64, Vector{ComplexF64}})
    tid = Threads.threadid()
    buf = LINEAR_BUFFERS[tid]

    broadcast!(*, buf, t, vec_lap)
    broadcast!(exp,  buf, buf)
    copyto!(Lambda.diag, buf)

    return nothing
end

function Linear(Lambda::Diagonal{ComplexF64, Vector{ComplexF64}}, u_in::Matrix{ComplexF64},u_out::Matrix{ComplexF64})

    tid = Threads.threadid()
    buf = MC_BUFFERS[tid]
    dst2D_I!(u_in, buf.mc_1)
    mul!(buf.mc_2, buf.mc_1, Lambda)
    mul!(buf.mc_1, Lambda, buf.mc_2)
    dst2D_I!(buf.mc_1, u_out)

    return nothing
end

function NonLinear(t::Float64, u_in::Matrix{ComplexF64},u_out::Matrix{ComplexF64})

    tid = Threads.threadid()
    buf = MCR_BUFFERS[tid]

    Phi_function!(u_in, buf.mr)
    broadcast!(*, buf.mc, 2.0im * gamma * t, buf.mr)
    broadcast!(exp, buf.mc, buf.mc)
    broadcast!(.*, u_out, buf.mc, u_in)

    return nothing
end




