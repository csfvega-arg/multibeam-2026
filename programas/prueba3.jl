using FFTW
using LinearAlgebra
using BenchmarkTools

const L = 512
const dim = L - 1

######################## Constantes ###################################################################################
const R = 40.0
const nu = 500.0
const q = 2.0
const sigma = 1.0
const gamma = 1.0

const theta = π / (2 * R)
const delta = 2 * R / L 
const c1 = 0.25 * delta^2 * theta^2 * sigma
const c2 = delta^2 * gamma

######################## Mallas y Laplaciano ##########################################################################
const xl = -R + delta : delta : R - delta
const ym = -R + delta : delta : R - delta
const Laplace = [j^2 + k^2 for j in 1:dim, k in 1:dim]

######################## Núcleo de convolución ########################################################################
const G = [2 / (nu * theta^2 * (λ^2 + μ^2) + 2 * q) for λ in 1:dim, μ in 1:dim]

######################## Buffers y Plan ###############################################################################
#= const plan_dst = FFTW.plan_r2r(zeros(Float64, dim), FFTW.RODFT00, flags=FFTW.PATIENT)

const DST_BUFFERS = [(
    real_buf = Vector{Float64}(undef, dim),
    imag_buf = Vector{Float64}(undef, dim),
    temp_in = Vector{Float64}(undef, dim),
    temp_out = Vector{Float64}(undef, dim),
    real_view = Vector{Float64}(undef, dim),
    imag_view = Vector{Float64}(undef, dim)
) for _ in 1:Threads.nthreads()]
 =#
struct DSTBuffer
    plan::FFTW.r2rFFTWPlan
    real_buf::Vector{Float64}
    imag_buf::Vector{Float64}
    temp_in::Vector{Float64}
    temp_out::Vector{Float64}
    real_view::Vector{Float64}
    imag_view::Vector{Float64}
end

function create_dst_buffers(L::Int, nthreads::Int)
    dim = L - 1
    return [DSTBuffer(
        FFTW.plan_r2r(zeros(Float64, dim), FFTW.RODFT00, flags=FFTW.PATIENT),
        Vector{Float64}(undef, dim),
        Vector{Float64}(undef, dim),
        Vector{Float64}(undef, dim),
        Vector{Float64}(undef, dim),
        Vector{Float64}(undef, dim),  
        Vector{Float64}(undef, dim)
    ) for _ in 1:nthreads]
end

const DST_BUFFERS = create_dst_buffers(L, Threads.nthreads())

######################## DST-I 1D y 2D ################################################################################
function dst1D_I!(input::Vector{Float64}, output::Vector{Float64}, buffers)
    copyto!(buffers.temp_in, input)
    mul!(buffers.temp_out, buffers.plan, buffers.temp_in)
    output .= buffers.temp_out
end

#= function dst2D_I!(u::Matrix{T}, result::Matrix{T}) where {T <: Union{Float64, ComplexF64}}
    tid = Threads.threadid()
    buf = DST_BUFFERS[tid]

    for j in axes(u, 2)
        for i in 1:dim
            val = u[i, j]
            buf.real_buf[i] = T <: ComplexF64 ? real(val) : val
            if T <: ComplexF64
                buf.imag_buf[i] = imag(val)
            end
        end

        dst1D_I!(buf.real_buf, buf.real_view, buf)
        if T <: ComplexF64
            dst1D_I!(buf.imag_buf, buf.imag_view, buf)
        end

        for i in 1:dim
            result[i, j] = T <: ComplexF64 ? ComplexF64(buf.real_view[i], buf.imag_view[i]) : buf.real_view[i]
        end
    end

    for i in axes(result, 1)
        for j in 1:dim
            val = result[i, j]
            buf.real_buf[j] = T <: ComplexF64 ? real(val) : val
            if T <: ComplexF64
                buf.imag_buf[j] = imag(val)
            end
        end

        dst1D_I!(buf.real_buf, buf.real_view, buf)
        if T <: ComplexF64
            dst1D_I!(buf.imag_buf, buf.imag_view, buf)
        end

        for j in 1:dim
            result[i, j] = T <: ComplexF64 ? ComplexF64(buf.real_view[j], buf.imag_view[j]) / (2L) : buf.real_view[j] / (2L)
        end
    end

    return nothing
end =#

function dst2D_I!(u::Matrix{T}, result::Matrix{T}) where {T <: Union{Float64, ComplexF64}}
    tid = Threads.threadid()
    buf = DST_BUFFERS[tid]

    for j in axes(u, 2)
        for i in 1:dim
            val = u[i, j]
            buf.real_buf[i] = T <: ComplexF64 ? real(val) : val
            if T <: ComplexF64
                buf.imag_buf[i] = imag(val)
            end
        end

        dst1D_I!(buf.real_buf, buf.real_view, buf)
        if T <: ComplexF64
            dst1D_I!(buf.imag_buf, buf.imag_view, buf)
        end

        for i in 1:dim
            result[i, j] = T <: ComplexF64 ? ComplexF64(buf.real_view[i], buf.imag_view[i]) : buf.real_view[i]
        end
    end

    for i in axes(result, 1)
        for j in 1:dim
            val = result[i, j]
            buf.real_buf[j] = T <: ComplexF64 ? real(val) : val
            if T <: ComplexF64
                buf.imag_buf[j] = imag(val)
            end
        end

        dst1D_I!(buf.real_buf, buf.real_view, buf)
        if T <: ComplexF64
            dst1D_I!(buf.imag_buf, buf.imag_view, buf)
        end

        for j in 1:dim
            result[i, j] = T <: ComplexF64 ? ComplexF64(buf.real_view[j], buf.imag_view[j]) / (2L) : buf.real_view[j] / (2L)
        end
    end

    return nothing
end

######################## Buffers por funcional ########################################################################
const PHI_BUFFERS = [Matrix{Float64}(undef, dim, dim) for _ in 1:Threads.nthreads()]
const GRAD_BUFFERS = [(dst_u = Matrix{ComplexF64}(undef, dim, dim), 
                           w = Matrix{Float64}(undef, dim, dim)) for _ in 1:Threads.nthreads()]
const E_BUFFERS = deepcopy(GRAD_BUFFERS)
const I_BUFFERS = [(dst_phi = Matrix{Float64}(undef, dim, dim), 
              w = Matrix{Float64}(undef, dim, dim)) for _ in 1:Threads.nthreads()]

######################## Funcional Φ ##################################################################################
function Phi_function!(u::Matrix{ComplexF64}, phi::Matrix{Float64})
    tid = Threads.threadid()
    buf = PHI_BUFFERS[tid]
    broadcast!(abs2, buf, u)
    dst2D_I!(buf, buf)
    broadcast!(*, buf, G, buf)
    dst2D_I!(buf, buf)
    copyto!(phi, buf)
end

######################## Gradiente ####################################################################################
function Grad_2(u::Matrix{ComplexF64})
    tid = Threads.threadid()
    buf = GRAD_BUFFERS[tid]
    dst2D_I!(u, buf.dst_u)
    broadcast!(abs2, buf.w, buf.dst_u)
    return sum(buf.w)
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
    return c1 * grad_u2 - c2 * phi_u2
end

######################## Funcional I ##################################################################################
function I(phi::Matrix{Float64})
    tid = Threads.threadid()
    buf = I_BUFFERS[tid]
    dst2D_I!(phi, buf.w)
    broadcast!(.*, buf.w, buf.w, Laplace)
    grad_phi2 = sum(buf.w)
    @. buf.w = phi^2
    phi2 = sum(buf.w)
    return delta^2 * (0.25 * nu * grad_phi2 + 0.5 * q * phi2)
end

######################## Funcional J ##################################################################################
function J(u::Matrix{ComplexF64}, phi::Matrix{Float64})
    return E(u, phi) + I(phi)
end

######################## Datos ########################################################################################

u = [sin(2 * theta * (xl[l] + R)) * sin(3 * theta * (ym[m] + R)) + 0.0im for l in 1:dim, m in 1:dim];

result = similar(u);
dst_u = dst2D_I!(u, result);

result2 = similar(u);
dst2_u = dst2D_I!(result, result2);

println("Diferencia entre u y DST^2 u:", maximum(abs.(u .- result2)))

phi = Matrix{Float64}(undef, dim, dim);

#######################################################################################################################

######################## Métodos de Splitting #########################################################################

struct Metodo
    n_steps :: Int
    m :: Vector{Int}
    weight :: Vector{Float64}
end

const metodo_4 = Metodo(2, [1,2], [-1/6, 2/3])

const metodo_6 = Metodo(3, [1,2,3], [1/48, -8/15, 81/80])

const metodo_8 = Metodo(4, [1,2,3,4], [-1/720, 8/45, -729/560, 512/315])

const metodo_12 = Metodo(6, [1,2,3,4,5,6], [-1/604800, 4/945, -2187/8960, 32768/14175, -9765625/1596672, 8748/1925])

######################## Operador lineal ##############################################################################

struct LinearParameter
    Lambda::Matrix{ComplexF64}
end

#= function linear(u::Matrix{Float}, parameter::LinearParameter)
    u_output = zerosbeam()
    for j in 1:N
        Lambda = Λ(0.5im * σ[j] * θ^2 * h)
        u_output[j] = dst(Lambda * dst(u_input[j]) * Lambda)
    end
    return u_output
end =#

Δ = zeros(Float64, (L-1,L-1))
for λ in 1:L-1
    for μ in 1:L-1
        Δ[λ,μ] = -theta^2 * (λ^2 + μ^2)
    end
end

#= h = 0.02;

Λ = zeros(ComplexF64, (L-1,L-1))
for λ in 1:L-1
    for μ in 1:L-1
        Λ[λ,μ] = exp(0.5im * sigma * theta^2 * h * (λ^2 + μ^2))
    end
end
 =#

function Lambda(t::T, Lam::Matrix{T}) where {T <: Union{Float64, ComplexF64}}
    for λ in 1:L-1
        for μ in 1:L-1
            Lam[λ,μ] = exp(t * (λ^2 + μ^2))
        end
    end
    return nothing
end


function linear(u_input::Matrix{ComplexF64}, u_output::Matrix{ComplexF64}, param::Matrix{ComplexF64})
    dst2D_I!(u_input, u_output)
    broadcast!( .*, u_output, param, u_output)
    dst2D_I!(u_output, u_output)
    return nothing
end