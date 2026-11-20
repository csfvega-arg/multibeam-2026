
######################## Transformada discreta seno (tipo I) ##################

# Necesita: L

function dst(u::Matrix{ComplexF64})
    U = zeros(ComplexF64, (2*L, 2*L))
    f = 2:1:L
    b = 2*L:-1:L+2

    U[f, f] = -u
    U[f, b] =  u
    U[b, f] =  u
    U[b, b] = -u

    return 0.5 * fft(U)[2:L,2:L]/L
end

function dst(phi::Matrix{Float64})
    return real(dst(phi.+0.0im))
end

# Necesita: L 

function dst(u::Array{Complex{Float64}, 3})
    U = similar(u)
    @threads for j in 1:N
        U[j,:,:] = dst(u[j,:,:])
    end
    return U
end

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

function Phi_function(u::Matrix{ComplexF64})
    w = dst(abs2.(u))
    return real(dst(G .* w))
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

function E(u::Matrix{ComplexF64}, phi::Matrix{Float64})
    w = dst(u)
    grad_u = real(sum(conj(w) .* (Lap * w + w * Lap)))
    phi_u2 = real(sum(phi .* abs2.(u)))
    return delta^2 * (0.25 * sigma * grad_u - gamma * phi_u2)
end

# Necesita L, R, sigma, gamma

function E(u_phi::Beam)
    w = dst(u_phi.u)
    ener = 0.0
    for j in 1:N
        u_j = view(u_phi.u,j,:,:)
        w_j = view(w,j,:,:)
        grad_u = real(sum(conj(w_j) .* (Lap * w_j + w_j * Lap)))
        phi_u2 = real(sum(u_phi.phi .* abs2.(u_j)))
        ener += 0.25 * sigma * grad_u - gamma * phi_u2
    end
    return delta^2 * ener
end

######################## Funcional J ##########################################

# Necesita L, R, sigma, gamma, nu, q

function J(u::Matrix{ComplexF64}, phi::Matrix{Float64})
    w = dst(phi)
    grad_phi = real(tr(w' * (Lap * w + w * Lap)))
    norm_phi = real(tr(phi' * phi))
    return E(u, phi) + delta^2 * (0.25 * nu * grad_phi + 0.5 * q * norm_phi)
end

###############################################################################
#                        Integradores básicos                                 #
###############################################################################

######################## Integrador Lineal (A) ################################

function Lambda(s::Float64)
    diag = exp.(-s * (1:L-1).^2)
    return Diagonal(diag)
end

function linear(t::Float64, u_phi)
    Lambda_u = Lambda(0.5 * sigma * t * theta^2)
    Lambda_phi = Lambda(0.5 * nu * t * theta^2)

    u, phi = u_phi
    u_fft = dst(u)
    phi_fft = dst(phi)

    u_transformed = Lambda_u * u_fft * Lambda_u
    phi_transformed = Lambda_phi * phi_fft * Lambda_phi

    u_result = dst(u_transformed)
    phi_result = exp(-q * t) * real(dst(phi_transformed))

    return u_result, phi_result
end

######################## Integrador no lineal (B1) ############################

function fb1(t::Float64, u::ComplexF64, phi::Float64)
    epsilon = phi^2 - 0.5 * abs2(u)
    if epsilon > 0
        kappa = sqrt(epsilon)
        den = kappa * cosh(2 * kappa * t) - phi * sinh(2 * kappa * t)
        u_res = kappa * u / den
        phi_res = real(kappa * (phi * cosh(2 * kappa * t) 
        - kappa * sinh(2 * kappa * t)) / den)
    elseif epsilon < 0
        kappa = sqrt(-epsilon)
        den = kappa * cos(2 * kappa * t) - phi * sin(2 * kappa * t)
        u_res = kappa * u / den
        phi_res = real(kappa * (phi * cos(2 * kappa * t) 
        + kappa * sin(2 * kappa * t)) / den)
    else
        den = 1 - 2 * t * phi
        u_res = u / den
        phi_res = phi / den
    end

    return u_res, phi_res
end

######################## Paso no lineal B1 con paralelización #################

function nonlinearB1(h, u_phi)
    u, phi = u_phi
    L, M = size(u)
    
    u_out = Array{ComplexF64}(undef, L, M)
    phi_out = Array{Float64}(undef, L, M)

    @threads for l in 1:L
        for m in 1:M
            u_out[l, m], phi_out[l, m] = fb1(h, u[l, m], phi[l, m])
        end
    end

    return u_out, phi_out
end

######################## Integrador B2 ########################################

function nonlinearB2(t, u_phi)

    u, phi = u_phi
    ener = E(u, phi)
    div = sqrt(1 - 2 * ener * t / p)
    return u./div, phi
end

###############################################################################
#                        Integradores TSM                                     #
###############################################################################

######################## Integrador Lie-Trotter ###############################

function lietrotterB(s, h, u_phi, ord)
    hs = h/s
    u_output = u_phi
    if ord == 'a'
        for i in 1:s
            u_output = nonlinearB1(hs, u_output)
            u_output = nonlinearB2(hs, u_output)
        end
        return u_output
    elseif ord == 'b'
        for i in 1:s
            u_output = nonlinearB2(hs, u_output)
            u_output = nonlinearB1(hs, u_output)
        end
        return u_output
    else
        println("Error")
    end
end

function lietrotter(s, h, u_phi, ord)
    hs = h/s
    u_output = u_phi
    if ord == 'a'
        for i in 1:s
            u_output = linear(hs, u_output)
            u_output = nonlinearB(hs, u_output)
        end
        return u_output
    elseif ord == 'b'
        for i in 1:s
            u_output = nonlinearB(hs, u_output)
            u_output = linear(hs, u_output)
        end
        return u_output
    else
        println("Error")
    end
end

######################## Integrador B (4º orden) ##############################

weights4 = [-1/6, 2/3]

function nonlinearB_4(h::Float64, u_phi)
    U_results = Vector{Matrix{ComplexF64}}(undef, 4)
    Phi_results = Vector{Matrix{Float64}}(undef, 4)
    for i in 1:2
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        U_results[2*i-1], Phi_results[2*i-1] = lietrotterB(i, h, u_phi, 'a')
        U_results[2*i], Phi_results[2*i] = lietrotterB(i, h, u_phi, 'b')
    end
    u_out = zeros(ComplexF64,(L-1,L-1))
    phi_out = zeros(Float64,(L-1,L-1))
    for i in 1:2
        u_out += weights4[i] * (U_results[2*i-1] + U_results[2*i])
        phi_out += weights4[i] * (Phi_results[2*i-1] + Phi_results[2*i])
    end
    return u_out, phi_out
end


######################## Integrador B (6º orden) ##############################

weights6 = [1/48, -8/15, 81/80]

function nonlinearB_6(h::Float64, u_phi)
    U_results = Vector{Matrix{ComplexF64}}(undef, 6)
    Phi_results = Vector{Matrix{Float64}}(undef, 6)
    for i in 1:3
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        U_results[2*i-1], Phi_results[2*i-1] = lietrotterB(i, h, u_phi, 'a')
        U_results[2*i], Phi_results[2*i] = lietrotterB(i, h, u_phi, 'b')
    end
    u_out = zeros(ComplexF64,(L-1,L-1))
    phi_out = zeros(Float64,(L-1,L-1))
    for i in 1:3
        u_out += weights6[i] * (U_results[2*i-1] + U_results[2*i])
        phi_out += weights6[i] * (Phi_results[2*i-1] + Phi_results[2*i])
    end
    return u_out, phi_out
end

######################## Integrador B (8º orden) ##############################

weights8 = [-1/720, 8/45, -729/560, 512/315]

function nonlinearB_8(h::Float64, u_phi)
    U_results = Vector{Matrix{ComplexF64}}(undef, 8)
    Phi_results = Vector{Matrix{Float64}}(undef, 8)
    for i in 1:4
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        U_results[2*i-1], Phi_results[2*i-1] = lietrotterB(i, h, u_phi, 'a')
        U_results[2*i], Phi_results[2*i] = lietrotterB(i, h, u_phi, 'b')
    end
    u_out = zeros(ComplexF64,(L-1,L-1))
    phi_out = zeros(Float64,(L-1,L-1))
    for i in 1:4
        u_out += weights8[i] * (U_results[2*i-1] + U_results[2*i])
        phi_out += weights8[i] * (Phi_results[2*i-1] + Phi_results[2*i])
    end
    return u_out, phi_out
end

######################## Integrador B #########################################

function nonlinearB(h::Float64, u_phi)

   return nonlinearB_6(h, u_phi)

end

######################## Integrador TSM (4º orden) ############################

weights4 = [-1/6, 2/3]

function tsm_4(h::Float64, u_phi)
    U_results = Vector{Matrix{ComplexF64}}(undef, 4)
    Phi_results = Vector{Matrix{Float64}}(undef, 4)
    for i in 1:2
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        U_results[2*i-1], Phi_results[2*i-1] = lietrotter(i, h, u_phi, 'a')
        U_results[2*i], Phi_results[2*i] = lietrotter(i, h, u_phi, 'b')
    end
    u_out = zeros(ComplexF64,(L-1,L-1))
    phi_out = zeros(Float64,(L-1,L-1))
    for i in 1:2
        u_out += weights4[i] * (U_results[2*i-1] + U_results[2*i])
        phi_out += weights4[i] * (Phi_results[2*i-1] + Phi_results[2*i])
    end
    return u_out, phi_out
end

######################## Integrador TSM (6º orden) ############################

weights6 = [1/48, -8/15, 81/80]

function tsm_6(h::Float64, u_phi)
    U_results = Vector{Matrix{ComplexF64}}(undef, 6)
    Phi_results = Vector{Matrix{Float64}}(undef, 6)
    #@threads for i in 1:3
    for i in 1:3
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        U_results[2*i-1], Phi_results[2*i-1] = lietrotter(i, h, u_phi, 'a')
        U_results[2*i], Phi_results[2*i] = lietrotter(i, h, u_phi, 'b')
    end
    u_out = zeros(ComplexF64,(L-1,L-1))
    phi_out = zeros(Float64,(L-1,L-1))
    for i in 1:3
        u_out += weights6[i] * (U_results[2*i-1] + U_results[2*i])
        phi_out += weights6[i] * (Phi_results[2*i-1] + Phi_results[2*i])
    end
    return u_out, phi_out
end

######################## Integrador TSM (8º orden) ############################

weights8 = [-1/720, 8/45, -729/560, 512/315]

function tsm_8(h::Float64, u_phi)
    U_results = Vector{Matrix{ComplexF64}}(undef, 8)
    Phi_results = Vector{Matrix{Float64}}(undef, 8)
    for i in 1:4
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        U_results[2*i-1], Phi_results[2*i-1] = lietrotter(i, h, u_phi, 'a')
        U_results[2*i], Phi_results[2*i] = lietrotter(i, h, u_phi, 'b')
    end
    u_out = zeros(ComplexF64,(L-1,L-1))
    phi_out = zeros(Float64,(L-1,L-1))
    for i in 1:4
        u_out += weights8[i] * (U_results[2*i-1] + U_results[2*i])
        phi_out += weights8[i] * (Phi_results[2*i-1] + Phi_results[2*i])
    end
    return u_out, phi_out
end

######################## Integrador TSM ######################################

function tsm(h::Float64, u_phi)

    return tsm_8(h, u_phi)
 
 end

######################## Graficador ###########################################

nx = ny = 500

Rx = Ry = 12.0

δx = 2 * Rx / nx

δy = 2 * Ry / ny

x_graf = -Rx + δx : δx : Rx - δx

y_graf = -Ry + δy : δy : Ry - δy

Mx = [sin(λ * theta * (x_graf[l] + R)) for l in 1:nx-1, λ in 1:L-1]

My = [sin(μ * theta * (y_graf[m] + R)) for μ in 1:L-1, m in 1:ny-1]

function mapa_color(u, bar)
    
    u_fft = 2/L * dst(u)
    u_interp = abs.(Mx * u_fft * My)
    heatmap(y_graf, x_graf, u_interp', size = (220, 200), colorbar = bar, 
    c=cgrad([:blue, :white,:red, :yellow]),
    xticks=(-10:5:10),#cr =:jet, 
    yticks=(-10:5:10),
    tickfontsize = 5, aspect_ratio=:equal)
    
end

function rxy(u)
    unos = ones(Float64,L-1)
    rx = sqrt(0.5 * delta^2/p * (unos' * abs2.(u) * (xl.^2)))
    return rx
end