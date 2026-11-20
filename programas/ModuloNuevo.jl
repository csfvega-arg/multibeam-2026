######################## Transformada discreta seno (tipo I) ##################

function dst!(u::Matrix{ComplexF64}, DSTu::Matrix{ComplexF64},
              U_list::Vector{Matrix{ComplexF64}}, 
              fft_plan_list)

    tid = Threads.threadid()
    U = U_list[tid]
    plan = fft_plan_list[tid]

    # Verificación de tamaños
    @assert size(U) == size(plan) "El plan FFT no coincide con el tamaño de U"

    # Armado de la matriz U (sin fill! innecesario)
    U[2:L, 2:L] .= -u
    U[2:L, 2L:-1:L+2] .= u
    U[2L:-1:L+2, 2:L] .= u
    U[2L:-1:L+2, 2L:-1:L+2] .= -u

    # FFT in-place (correcto para planes precalculados)
    mul!(U, plan, U)  # Equivalente a `plan * U` pero in-place

    # Asignación eficiente a DSTu
    @views DSTu[:, :] .= 0.5 .* U[2:L, 2:L] ./ L

    return nothing
end

#= function dst!(u::Matrix{Float64}, DSTu::Matrix{Float64},
              U_list::Vector{Matrix{ComplexF64}}, fft_plan_list)

    tid = Threads.threadid()

    U = U_list[tid]
    plan = fft_plan_list[tid]

    fill!(U, 0.0 + 0im)

    U[2:L, 2:L] .= -complex.(u)
    U[2:L, 2L:-1:L+2] .= complex.(u)
    U[2L:-1:L+2, 2:L] .= complex.(u)
    U[2L:-1:L+2, 2L:-1:L+2] .= -complex.(u)

    fft!(U, plan)

    DSTu .= 0.5 * real.(U[2:L, 2:L]) ./ L

    return nothing
end


#= function dst(u::Array{Complex{Float64}, 3})
    U = similar(u)
    @threads for j in 1:N
        U[j,:,:] = dst(u[j,:,:])
    end
    return U
end =#

######################## Definición de las mallas de x e y ####################

# Necesita L, R

theta = π / (2 * R)

Lap = diagm(theta^2 * (1:L-1).^2)

delta = 2 * R / L 

xl = -R + delta : delta : R - delta

ym = -R + delta : delta : R - delta

######################## Núcleo de convolución ################################

# Necesita L, R, nu, q

G = [2 / (nu * theta^2 * (λ^2 + μ^2) + 2 * q) for λ in 1:L-1, μ in 1:L-1]

######################## Función Phi ##########################################

# Necesita L, R, nu, q

function Phi_function(u::Matrix{ComplexF64}, phi::Matrix{Float64}, Raux::Vector{Matrix{Float64}},
              U_list::Vector{Matrix{ComplexF64}}, fft_plan_list)

    tid = Threads.threadid()

    w = Raux[tid]

    w .= G .* abs2.(u)

    dst!(w, phi, U_list, fft_plan_list)

    return nothing
end

###############################################################################
#                        Funcionales                                          #
###############################################################################

######################## Funcional de potencia ################################

# Necesita L, R

function P(u::Matrix{ComplexF64}, phi::Matrix{Float64})
    return 0.5 * delta^2 * sum(abs2.(u))        #real(tr(u' * u))
end

######################## Funcional de energía #################################

# Necesita L, R, sigma, gamma

function E(u::Matrix{ComplexF64}, phi::Matrix{Float64},
           Caux::Vector{Matrix{ComplexF64}},
           U_list::Vector{Matrix{ComplexF64}}, 
           fft_plan_list)

    tid = Threads.threadid()

    w = Caux[tid]

    dst!(u, w, U_list, fft_plan_list)

    Ener = 0.25 * sigma * real(sum(conj(w) .* (Lap * w + w * Lap)))

    Ener -= gamma * real(sum(phi .* abs2.(u)))

    return delta^2 * Ener
end


######################## Funcional J ##########################################

# Necesita L, R, sigma, gamma, nu, q

function J(u::Matrix{ComplexF64}, phi::Matrix{Float64})
    w = dst(phi)
    grad_phi = real(tr(w' * (Lap * w + w * Lap)))
    norm_phi = real(tr(phi' * phi))
    return E(u, phi) + delta^2 * (0.25 * nu * grad_phi + 0.5 * q * norm_phi)
end

#= function V(u::Matrix{ComplexF64}, phi::Matrix{Float64},
           Raux::Vector{Matrix{ComplexF64}},
           U_list::Vector{Matrix{ComplexF64}}, 
           fft_plan_list)

    tid = Threads.threadid()

    w = Raux[tid]

    Jfunc = E(u::Matrix{ComplexF64}, phi::Matrix{Float64},
           Caux::Vector{Matrix{ComplexF64}},
           U_list::Vector{Matrix{ComplexF64}}, 
           fft_plan_list)

    dst!(phi, w, U_list, fft_plan_list)

end =# =#