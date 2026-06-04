"""
PROYECTO SIMULACIÓN DE SATÉLITE - EPN (VERSIÓN INTEGRAL RK4)
Autor: JOSE VINICIO JIMENEZ JIMENEZ
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider, Button
from matplotlib.gridspec import GridSpec
from matplotlib.animation import FuncAnimation
import matplotlib.patches as patches

# --- CONSTANTES FÍSICAS ---
G = 6.67430e-11
M_TIERRA_DEFAULT = 5.972e24
R_TIERRA = 6.371e6

# --- PARÁMETROS INICIALES ---
masa_tierra = M_TIERRA_DEFAULT
altura_inicial_km = 5000  
velocidad_inicial = 7500
dt = 20                   
tiempo_rapidez = 1.0

# Inicialización de la infraestructura gráfica
fig = plt.figure(figsize=(15, 9))
gs = GridSpec(2, 2, width_ratios=[1.2, 1], height_ratios=[1, 1], wspace=0.25, hspace=0.3)

# Subplot 3D: Trayectoria espacial
ax3d = fig.add_subplot(gs[:, 0], projection='3d')
ax3d.set_title("Órbita del Satélite en el Espacio de Fases (3D)", fontsize=11, fontweight='bold')
LIMIT_3D = 3e7
ax3d.set_xlim([-LIMIT_3D, LIMIT_3D])
ax3d.set_ylim([-LIMIT_3D, LIMIT_3D])
ax3d.set_zlim([-LIMIT_3D, LIMIT_3D])

# Subplot 2D: Dinámica Temporal
ax_vars = fig.add_subplot(gs[0, 1])
ax_vars.set_title("Evolución de Variables Dinámicas vs Tiempo", fontsize=10)
ax_vars.set_xlabel("Tiempo (s)")
ax_vars.grid(True, linestyle='--', alpha=0.6)
ax_ac = ax_vars.twinx()

ax_vars.set_ylabel("Velocidad (m/s)", color='tab:blue')
ax_ac.set_ylabel("Aceleración (m/s²)", color='tab:orange')

line_v, = ax_vars.plot([], [], 'b-', label='Velocidad')
line_ac, = ax_ac.plot([], [], 'orange', label='Aceleración')

# Subplot 2D: Proyección Plana XY y Contorno de Potencial
ax_orbita_2d = fig.add_subplot(gs[1, 1])
ax_orbita_2d.set_title("Proyección en el Plano Orbital XY y Campo de Potencial", fontsize=10)
ax_orbita_2d.set_xlim(-LIMIT_3D, LIMIT_3D)
ax_orbita_2d.set_ylim(-LIMIT_3D, LIMIT_3D)
ax_orbita_2d.grid(True, linestyle='--', alpha=0.5)

# Renderizado del campo de potencial Newtoniano
resolucion = 200
x_grid = np.linspace(-LIMIT_3D, LIMIT_3D, resolucion)
y_grid = np.linspace(-LIMIT_3D, LIMIT_3D, resolucion)
X, Y = np.meshgrid(x_grid, y_grid)
R_grid = np.sqrt(X**2 + Y**2)
R_grid[R_grid < R_TIERRA] = np.nan
V_potencial = -G * masa_tierra / R_grid
potencial_contour = ax_orbita_2d.contourf(X, Y, V_potencial, levels=30, cmap='inferno', alpha=0.4)

sat_point_2d, = ax_orbita_2d.plot([], [], 'ro', markersize=6)
orb_path_2d, = ax_orbita_2d.plot([], [], 'r--', linewidth=1)

info_text = ax_orbita_2d.text(0.05, 0.95, "", transform=ax_orbita_2d.transAxes,
                              ha='left', va='top', fontsize=9,
                              bbox=dict(facecolor='white', alpha=0.8, boxstyle="round,pad=0.5"))

# Geometría de la Tierra
u, v = np.mgrid[0:2*np.pi:30j, 0:np.pi:15j]
x_earth = R_TIERRA * np.cos(u) * np.sin(v)
y_earth = R_TIERRA * np.sin(u) * np.sin(v)
z_earth = R_TIERRA * np.cos(v)
ax3d.plot_surface(x_earth, y_earth, z_earth, color='royalblue', alpha=0.6, edgecolor='w', linewidth=0.1)
ax_orbita_2d.add_patch(patches.Circle((0, 0), R_TIERRA, color='royalblue', alpha=0.7, zorder=3))

# --- MÉTODOS DE INTEGRACIÓN NUMÉRICA ---

def ecuaciones_movimiento(pos, m_tierra):
    r_mag = np.linalg.norm(pos)
    if r_mag < R_TIERRA:
        return np.zeros(3)
    return - (G * m_tierra / r_mag**3) * pos

def integrador_rk4(pos, vel, m_tierra, step):
    v1 = vel
    a1 = ecuaciones_movimiento(pos, m_tierra)
    
    pos2 = pos + v1 * (step / 2.0)
    vel2 = vel + a1 * (step / 2.0)
    v2 = vel2
    a2 = ecuaciones_movimiento(pos2, m_tierra)
    
    pos3 = pos + v2 * (step / 2.0)
    vel3 = vel + a2 * (step / 2.0)
    v3 = vel3
    a3 = ecuaciones_movimiento(pos3, m_tierra)
    
    pos4 = pos + v3 * step
    vel4 = vel + a3 * step
    v4 = vel4
    a4 = ecuaciones_movimiento(pos4, m_tierra)
    
    pos_next = pos + (step / 6.0) * (v1 + 2.0*v2 + 2.0*v3 + v4)
    vel_next = vel + (step / 6.0) * (a1 + 2.0*a2 + 2.0*a3 + a4)
    return pos_next, vel_next

def iniciar_posicion():
    r0 = R_TIERRA + altura_inicial_km * 1e3
    pos = np.array([r0, 0.0, 0.0], dtype='float64')
    vel = np.array([0.0, velocidad_inicial, 0.0], dtype='float64')
    return pos, vel

sat_pos, sat_vel = iniciar_posicion()
positions_history = []
tiempos, velocidades, aceleraciones_centripetas = [], [], []

sat_traj, = ax3d.plot([sat_pos[0]], [sat_pos[1]], [sat_pos[2]], 'ro', markersize=5, zorder=5)
sat_path, = ax3d.plot([sat_pos[0]], [sat_pos[1]], [sat_pos[2]], 'r-', linewidth=1.2)

def update(frame):
    global sat_pos, sat_vel, positions_history, tiempos, velocidades, aceleraciones_centripetas

    r_mag = np.linalg.norm(sat_pos)
    
    if r_mag <= R_TIERRA:
        info_text.set_text("¡COLISIÓN DETECTADA!\nSatélite destruido por impacto.")
        return sat_traj, sat_path, sat_point_2d, orb_path_2d, line_v, line_ac, info_text

    dt_efectivo = dt * tiempo_rapidez
    sat_pos, sat_vel = integrador_rk4(sat_pos, sat_vel, masa_tierra, dt_efectivo)
    
    if len(positions_history) > 1500:
        positions_history.pop(0)
        tiempos.pop(0)
        velocidades.pop(0)
        aceleraciones_centripetas.pop(0)

    positions_history.append(sat_pos.copy())
    t_actual = frame * dt_efectivo
    tiempos.append(t_actual)

    v_mag = np.linalg.norm(sat_vel)
    velocidades.append(v_mag)
    
    ac_mag = (v_mag**2) / r_mag
    aceleraciones_centripetas.append(ac_mag)
    
    energia_especifica = 0.5 * v_mag**2 - (G * masa_tierra / r_mag)
    tipo_orbita = "Abierta (Hiperbólica)" if energia_especifica >= 0 else "Cerrada (Elíptica/Circular)"

    path_array = np.array(positions_history)

    # Actualizaciones gráficas
    sat_traj.set_data([sat_pos[0]], [sat_pos[1]])
    sat_traj.set_3d_properties(sat_pos[2])
    sat_path.set_data(path_array[:, 0], path_array[:, 1])
    sat_path.set_3d_properties(path_array[:, 2])

    sat_point_2d.set_data([sat_pos[0]], [sat_pos[1]])
    orb_path_2d.set_data(path_array[:, 0], path_array[:, 1])

    line_v.set_data(tiempos, velocidades)
    line_ac.set_data(tiempos, aceleraciones_centripetas)

    ax_vars.set_xlim(min(tiempos), max(tiempos) + dt_efectivo)
    ax_vars.set_ylim(0, max(velocidades) * 1.1)
    ax_ac.set_ylim(0, max(aceleraciones_centripetas) * 1.1)

    info_text.set_text(
        f"Tiempo Sim: {t_actual:.1f} s\n"
        f"Radio: {r_mag/1e3:.1f} km\n"
        f"Velocidad V: {v_mag:.1f} m/s\n"
        f"Aceleración a_c: {ac_mag:.3f} m/s²\n"
        f"Energía Esp: {energia_especifica/1e6:.2f} MJ/kg\n"
        f"Topología: {tipo_orbita}"
    )

    return sat_traj, sat_path, sat_point_2d, orb_path_2d, line_v, line_ac, info_text

# --- CONFIGURACIÓN DE INTERFAZ GRÁFICA INTERACTIVA ---
ax_slider_altura = plt.axes([0.1, 0.05, 0.25, 0.025])
slider_altura = Slider(ax_slider_altura, 'Altura (km)', 200, 40000, valinit=altura_inicial_km)

ax_slider_vel = plt.axes([0.1, 0.01, 0.25, 0.025])
slider_vel = Slider(ax_slider_vel, 'Velocidad (m/s)', 500, 12000, valinit=velocidad_inicial)

ax_slider_masa = plt.axes([0.5, 0.05, 0.25, 0.025])
slider_masa = Slider(ax_slider_masa, 'Masa M_T (kg)', 1e23, 1e25, valinit=masa_tierra)

ax_slider_tiempo = plt.axes([0.5, 0.01, 0.25, 0.025])
slider_tiempo = Slider(ax_slider_tiempo, 'Warp Tiempo', 0.1, 25, valinit=1.0, valstep=0.1)

ax_boton = plt.axes([0.83, 0.02, 0.12, 0.04])
boton_reset = Button(ax_boton, 'Reiniciar Órbita', color='lightgray', hovercolor='aquamarine')

def reiniciar_satelite(event=None):
    global sat_pos, sat_vel, positions_history, tiempos, velocidades, aceleraciones_centripetas
    global masa_tierra, altura_inicial_km, velocidad_inicial, tiempo_rapidez

    masa_tierra = slider_masa.val
    altura_inicial_km = slider_altura.val
    velocidad_inicial = slider_vel.val
    tiempo_rapidez = slider_tiempo.val

    sat_pos, sat_vel = iniciar_posicion()
    positions_history.clear()
    tiempos.clear()
    velocidades.clear()
    aceleraciones_centripetas.clear()

    fig.canvas.draw_idle()

def actualizar_altura(val):
    reiniciar_satelite()

def actualizar_velocidad(val):
    reiniciar_satelite()

def actualizar_masa(val):
    reiniciar_satelite()

def actualizar_rapidez(val):
    global tiempo_rapidez
    tiempo_rapidez = slider_tiempo.val

slider_altura.on_changed(actualizar_altura)
slider_vel.on_changed(actualizar_velocidad)
slider_masa.on_changed(actualizar_masa)
slider_tiempo.on_changed(actualizar_rapidez)
boton_reset.on_clicked(reiniciar_satelite)

ani = FuncAnimation(fig, update, interval=30, blit=False, cache_frame_data=False)
plt.show()