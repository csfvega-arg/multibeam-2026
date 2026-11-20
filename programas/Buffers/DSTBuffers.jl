module DSTBuffers

export DSTBuffer, create_dst_buffers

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
    plan = FFTW.plan_r2r(zeros(Float64, dim), FFTW.RODFT00, flags=FFTW.PATIENT)
    return [DSTBuffer(
        deepcopy(plan),
        Vector{Float64}(undef, dim),
        Vector{Float64}(undef, dim),
        Vector{Float64}(undef, dim),
        Vector{Float64}(undef, dim),
        Vector{Float64}(undef, dim),  
        Vector{Float64}(undef, dim)
    ) for _ in 1:nthreads]
end

end