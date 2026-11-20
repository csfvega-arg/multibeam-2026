using FFTW
using LinearAlgebra
using BenchmarkTools

const L = 256
const dim = L - 1

######################## Transformada DST-I ###########################################################################

# 1. Planes y buffers pre-asignados
const plan_dst = FFTW.plan_r2r(zeros(Float64, dim), FFTW.RODFT00, flags=FFTW.PATIENT)

# Buffers por thread (ahora con buffers para vistas)
const DST_BUFFERS = [(
    real_buf = Vector{Float64}(undef, dim),
    imag_buf = Vector{Float64}(undef, dim),
    temp_in = Vector{Float64}(undef, dim),
    temp_out = Vector{Float64}(undef, dim),
    real_view = Vector{Float64}(undef, dim),  # Buffer para vista real
    imag_view = Vector{Float64}(undef, dim)   # Buffer para vista imag
) for _ in 1:Threads.nthreads()]

# 2. Función base mejorada
function dst1D_I!(input::Vector{Float64}, output::Vector{Float64}, buffers)
    copyto!(buffers.temp_in, input)
    mul!(buffers.temp_out, plan_dst, buffers.temp_in)
    output .= buffers.temp_out
end

# 3. Versión definitiva sin allocs
function dst2D_I!(u::Matrix{Float64}, result::Matrix{Float64})
    tid = Threads.threadid()
    buf = DST_BUFFERS[tid]
    
    # Transformación por columnas
    for j in axes(u, 2)
        # Extraer componentes
        for i in 1:dim
            buf.real_buf[i] = u[i,j]
        end
        
        # Copiar vista real
        for i in 1:dim
            buf.real_view[i] = result[i,j]
        end
        
        dst1D_I!(buf.real_buf, buf.real_view, buf)
        
        # Escribir resultado
        for i in 1:dim
            result[i,j] = buf.real_view[i]
        end


    end
    
    # Transformación por filas
    for i in axes(result, 1)
        # Extraer componentes
        for j in 1:dim
            buf.real_buf[j] = result[i,j]
        end
        
        # Copiar vista real
        for j in 1:dim
            buf.real_view[j] = result[i,j]
        end
        
        dst1D_I!(buf.real_buf, buf.real_view, buf)
              
        # Escribir resultado
        for j in 1:dim
            result[i,j] = buf.real_view[j] ./ (2L)
        end
    end

    return nothing
end

# 3. Versión definitiva sin allocs
function dst2D_I!(u::Matrix{ComplexF64}, result::Matrix{ComplexF64})
    tid = Threads.threadid()
    buf = DST_BUFFERS[tid]
    
    # Transformación por columnas
    for j in axes(u, 2)
        # Extraer componentes
        for i in 1:dim
            buf.real_buf[i] = real(u[i,j])
            buf.imag_buf[i] = imag(u[i,j])
        end
        
        # Copiar vista real
        for i in 1:dim
            buf.real_view[i] = real(result[i,j])
        end
        
        dst1D_I!(buf.real_buf, buf.real_view, buf)
        
        # Copiar vista imag
        for i in 1:dim
            buf.imag_view[i] = imag(result[i,j])
        end
        
        dst1D_I!(buf.imag_buf, buf.imag_view, buf)
        
        # Escribir resultado
        for i in 1:dim
            result[i,j] = ComplexF64(buf.real_view[i], buf.imag_view[i])
        end


    end
    
    # Transformación por filas
    for i in axes(result, 1)
        # Extraer componentes
        for j in 1:dim
            buf.real_buf[j] = real(result[i,j])
            buf.imag_buf[j] = imag(result[i,j])
        end
        
        # Copiar vista real
        for j in 1:dim
            buf.real_view[j] = real(result[i,j])
        end
        
        dst1D_I!(buf.real_buf, buf.real_view, buf)
        
        # Copiar vista imag
        for j in 1:dim
            buf.imag_view[j] = imag(result[i,j])
        end
        
        dst1D_I!(buf.imag_buf, buf.imag_view, buf)
        
        # Escribir resultado
        for j in 1:dim
            result[i,j] = ComplexF64(buf.real_view[j], buf.imag_view[j]) ./ (2L)
        end
    end

    return nothing
end

u = rand(ComplexF64, dim, dim)
result = similar(u)

# 3. Prueba con datos conocidos
u = [i + j + 0.0im for i in 1:dim, j in 1:dim]  # Matriz de prueba
#= result = similar(u)
dst2D_I!(u, result)
result2 = similar(u)
dst2D_I!(result, result2)

println("Matriz de entrada:")
display(u)
println("\nResultado DST-I 2D:")
display(result)
println("\nResultado DST-I 2D: dos veces")
display(result2) =#

#######################################################################################################################

const R = 40.0
const nu = 500.0
const q = 2.0
const sigma = 1.0
const gamma = 1.0

######################## Definición de las mallas de x e y ############################################################

# Necesita L, R

const theta = π / (2 * R)

const Laplace = [j^2 + k^2 for j in 1:dim, k in 1:dim]

const delta = 2 * R / L 

const xl = -R + delta : delta : R - delta

const ym = -R + delta : delta : R - delta

const c1 = 0.25 * delta^2 * theta^2 * sigma

const c2 = delta^2 * gamma

######################## Núcleo de convolución ########################################################################

# Necesita L, R, nu, q

const G = [2 / (nu * theta^2 * (λ^2 + μ^2) + 2 * q) for λ in 1:L-1, μ in 1:L-1]

######################## Función Phi ##################################################################################

# Necesita L, R, nu, q

# Buffers por thread (ahora con buffers para vistas)
#= const PHI_BUFFERS = [(
    matrix_in = Matrix{ComplexF64}(undef, dim, dim),
    matrix_out = Matrix{Float64}(undef, dim, dim)) 
for _ in 1:Threads.nthreads()] =#

const PHI_BUFFERS = [
    Matrix{Float64}(undef, dim, dim)
for _ in 1:Threads.nthreads()]

function Phi_function!(u::Matrix{ComplexF64}, phi::Matrix{Float64})

    tid = Threads.threadid()

    buf = PHI_BUFFERS[tid]

    broadcast!(abs2, buf, u)

    dst2D_I!(buf, buf)
    
    broadcast!(*, buf, G, buf)

    dst2D_I!(buf, buf)
    
    copyto!(phi, buf)

    return nothing

end

phi = Matrix{Float64}(undef, (dim,dim))

#Phi_function!(u, phi)

display(phi)

######################## Función E ####################################################################################

const E_BUFFERS = [(
    dst_u = Matrix{ComplexF64}(undef, dim, dim),
    w =  Matrix{Float64}(undef, dim, dim),
    )
for _ in 1:Threads.nthreads()]

function E(u::Matrix{ComplexF64}, phi::Matrix{Float64})

    tid = Threads.threadid()

    buf = E_BUFFERS[tid]

    #= # w = |u|^2
    broadcast!(abs2, buf.w, u)

    # w[j, k] = w[j, k] .* phi[j, k], 1<= j,k <= dim
    broadcast!(.*, buf.w, buf.w, phi)

    phi_u2 = 0.0
    for i in eachindex(u) 
        phi_u2 += buf.w[i]
    end =#

    # w = |u|^2 .* phi en una sola operación
    @. buf.w = abs2(u) * phi
    phi_u2 = sum(buf.w)

    # dst_u = DST-I(u)
    dst2D_I!(u, buf.dst_u)

    # w = |dst_u|^2
    broadcast!(abs2, buf.w, buf.dst_u)
    broadcast!(.*, buf.w, buf.w, Laplace)

    grad_u2 = sum(buf.w)

    return c1 * grad_u2 - c2 * phi_u2
end

#= const E_BUFFERS = [(
    dst_u = Matrix{ComplexF64}(undef, dim, dim),
    w =  Matrix{Float64}(undef, dim, dim)
    )
for _ in 1:Threads.nthreads()]

function Energy(u::Matrix{ComplexF64}, phi::Matrix{Float64})

    tid = Threads.threadid()
    buf = E_BUFFERS[tid]

    # w = |u|^2 .* phi en una sola operación
    @. buf.w = abs2(u) * phi
    phi_u2 = sum(buf.w)

    # dst_u = DST-I(u)
    dst2D_I!(u, buf.dst_u)

    # w = |dst_u|^2
    broadcast!(abs2, buf.w, buf.dst_u)

    grad_u2 = 0.0
    for j in 1:dim
        for k in 1:dim
            grad_u2 += (j^2 + k^2) * buf.w[j,k]
        end
    end

    ener = c1 * grad_u2 - c2 * phi_u2

    return ener
end
 =#

 const F = [sin(pi * j * k / L) for j in 1:dim, k in 1:dim]

 const DST_AUX = [(
    tmp1 = Matrix{ComplexF64}(undef, dim, dim),
    tmp2 =  Matrix{ComplexF64}(undef, dim, dim),
    )
for _ in 1:Threads.nthreads()]

 function DSTI(u::Matrix{ComplexF64}, result::Matrix{ComplexF64})
   
    tid = Threads.threadid()
    
    buf = DST_AUX[tid]

    mul!(buf.tmp1, F, u)

    mul!(buf.tmp2, buf.tmp1, F)

    buf.tmp2 .*= 2 / L  

    copyto!(result, buf.tmp2)
    
    return nothing
 
end