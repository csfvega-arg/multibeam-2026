using Gtk

# Crear ventana
win = GtkWindow("Interfaz con dos botones", 400, 200)

# Contenedor vertical
vbox = GtkBox(:v)

# Cuadro de texto
entry = GtkEntry()
set_gtk_property!(entry, :placeholder_text, "Escribe algo aquí...")

# Etiqueta inicial
label = GtkLabel("Esperando entrada...")

# Botón para actualizar texto
btn_actualizar = GtkButton("Actualizar texto")

# Botón para cerrar aplicación
btn_cerrar = GtkButton("Cerrar aplicación")

# Acción de botón Actualizar
signal_connect(btn_actualizar, "clicked") do _
    texto = get_gtk_property(entry, :text, String)
    set_gtk_property!(label, :label, "Dijiste: $texto")
end

# Acción de botón Cerrar
signal_connect(btn_cerrar, "clicked") do _
    Gtk.destroy(win)
end

# Agregar widgets al contenedor
push!(vbox, entry)
push!(vbox, btn_actualizar)
push!(vbox, btn_cerrar)
push!(vbox, label)

# Agregar contenedor a la ventana
push!(win, vbox)

# Mostrar todo
showall(win)

# Mantener ventana abierta
Gtk.main()
