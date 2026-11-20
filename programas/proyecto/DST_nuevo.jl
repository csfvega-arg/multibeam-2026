

######################## DST-I para vectores reales ###################################################################

function dst1D_I!(input, output, buf)
    mul!(output, buf.plan, input)
end

######################## DST-I para matrices ##########################################################################

######################## DST-I para matrices reales

const DST_BUFFERS2D = [(
    plan = FFTW.plan_r2r(zeros(Float64, (dim, dim)), FFTW.RODFT00, flags=FFTW.PATIENT),
    R_matrix = Matrix{Float64}(undef, dim, dim),
    I_matrix = Matrix{Float64}(undef, dim, dim))
for _ in 1:Threads.nthreads()]

function  dst_I!(input::AbstractMatrix{Float64}, output::AbstractMatrix{Float64})

    tid = Threads.threadid()
    buf = DST_BUFFERS2D[tid].plan
    mul!(output, buf, input)
    output ./= (2L)

end

function  dst_I!(input::AbstractMatrix{ComplexF64}, output::AbstractMatrix{ComplexF64})

    tid = Threads.threadid()
    buf = DST_BUFFERS2D[tid]

    @views copyto!(buf.R_matrix, reinterpret(Float64, u)[1:2:end,:])
    @views copyto!(buf.I_matrix, reinterpret(Float64, u)[2:2:end,:])

    dst_I!(buf.R_matrix, buf.R_matrix)
    dst_I!(buf.I_matrix, buf.I_matrix)

    @inbounds for i in eachindex(output)
        output[i] = ComplexF64(buf.R_matrix[i], buf.I_matrix[i])
    end

end 

######################## DST-I para matrices complejas

function  dst2D_I!(u::AbstractMatrix{ComplexF64}, result::AbstractMatrix{ComplexF64})
    tid = Threads.threadid()
    buf = DST_BUFFERS[tid]

    for j in axes(u, 2)
        @inbounds for i in 1:dim
            val = u[i, j]
            buf.real_buf[i] = real(val)
            buf.imag_buf[i] = imag(val)
        end

        dst1D_I!(buf.real_buf, buf.real_view, buf)
        dst1D_I!(buf.imag_buf, buf.imag_view, buf)

        @inbounds for i in 1:dim
            result[i, j] = ComplexF64(buf.real_view[i], buf.imag_view[i])
        end
    end

    for i in axes(result, 1)
        for j in 1:dim
            val = result[i, j]
            buf.real_buf[j] = real(val)
            buf.imag_buf[j] = imag(val)
        end

        dst1D_I!(buf.real_buf, buf.real_view, buf)
        dst1D_I!(buf.imag_buf, buf.imag_view, buf)

        for j in 1:dim
            result[i, j] = ComplexF64(buf.real_view[j], buf.imag_view[j]) / (2L)
        end
    end

    return nothing
end 

######################## DST-I para 

function dst2D_I!(u::AbstractArray{ComplexF64,3}, result::AbstractArray{ComplexF64,3})

    @views for k in axes(u,3)
        dst2D_I!(u[:,:,k], result[:,:,k])
    end

    return nothing
end