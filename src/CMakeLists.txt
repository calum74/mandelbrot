if(MSVC)
    add_compile_options(/bigobj)
endif()

add_library(mandelbrot 
    animated_renderer.cpp
    calculation_pixmap.cpp
    calculation_progress.cpp
    displayed_orbit.cpp
    gradient_stack.cpp
    mandelbrot.cpp
    pixel_batch.cpp
    radius.cpp
    random_navigator.cpp
    register_fractals.cpp
    registry.cpp
    rendering_sequence.cpp
    rotational_center.cpp
    shader.cpp
    shader_impl.cpp
    shallow_clone.cpp
    shallow_clone_2_3.cpp
    shallow_clone_4_5.cpp
    shallow_clone_6_7.cpp
    view.cpp
    view_animation.cpp
    view_coords.cpp
    view_parameters.cpp
    view_pixmap.cpp)

target_include_directories(mandelbrot PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/../include)
