module DSTOperations

using ..Buffers

export dst2D_I!

######################## DST-I para vectores reales ###################################################################

function dst1D_I!(input::Vector{Float64}, output::Vector{Float64}, buffers)
    copyto!(buffers.temp_in, input)
    mul!(buffers.temp_out, plan_dst, buffers.temp_in)
    output .= buffers.temp_out
end

######################## DST-I para matrices reales ###################################################################

function dst2D_I!(u::Matrix{Float64}, result::Matrix{Float64})
    tid = Threads.threadid()
    buf = app_buffers.dst[tid]
    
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

######################## Versión para matrices complejas ##############################################################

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

end