######################## CONSTANTS ############################################
const TEST_CONSTANT = 42
######################## Model constants ######################################

# Constant ν: strength of the elastic response
const nu = 500.0

# Constant q: low-frequency pre-tilting field
const q = 2.0

# Constant σ: diffraction coefficients
const sigma = 1.0

# Constant γ: coupling coefficients
const gamma = 1.0

######################## Discretization constants #############################

# Square size
# The system is posed in a square of side 2R: Ω = [-R, R] × [-R, R].
const R = 50.0

# Discretization size
# Each side of the Ω square is divided into L intervals of length δ
const delta = 2 * R / L 

# Mesh points
const xl = -R + delta : delta : R - delta
const ym = -R + delta : delta : R - delta

# Time of integration
const T = 50.0

# Temporal steps
const h = 0.02

# Number of steps
const n_steps = Int(floor(T / h))

######################## Derived constants ####################################

const dim = L - 1
const theta = π / (2 * R)
const c_lap = 0.5 * theta^2 * sigma
const c1_E = 0.25 * delta^2 * theta^2 * sigma
const c2_E = delta^2 * gamma
const c1_I = 0.25 * delta^2 * theta^2 * nu
const c2_I = 0.5 * delta^2 * q

######################## Matrix constants #####################################

# Exponential
const vec_lap = -1.0im * c_lap * (1:1:dim).^2

# Inverse elliptic operator
const G = [2 / (nu * theta^2 * (λ^2 + μ^2) + 2 * q) for λ in 1:dim, μ in 1:dim]

# Laplacian
const Laplace = [j^2 + k^2 for j in 1:dim, k in 1:dim]

######################## Print ################################################

quiet = false

if !quiet
    println("MODEL CONSTANTS")
    @printf("\nConstant ν, strength of the elastic response: %4.1f", nu)
    @printf("\nConstant q, low-frequency pre-tilting field: %6.1f", q)
    @printf("\nConstant σ, diffraction coefficients: %13.1f", sigma)
    @printf("\nConstant γ, coupling coefficients: %16.1f", gamma)

    println("\n\nDISCRETIZATION CONSTANTS")
    println("\n- Spacial discretization")
    @printf("Constant R, square size: %12.1f", R)
    @printf("\nConstant L, number of intervals: %5d", L)
    @printf("\nConstant δ, discretization size: %4.3f", delta)
    println("\n\n- Temporal discretization")
    @printf("Constant n, number de steps: %5d", n_steps)
    @printf("\nConstant h, temporal step: %10.1e", h)
end
