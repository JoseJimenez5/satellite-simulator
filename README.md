# Simulador de Órbitas Satelitales mediante Runge-Kutta de Cuarto Orden (RK4)

**Autor:** José Vinicio Jiménez Jiménez  
**Institución:** Escuela Politécnica Nacional (EPN)  
**Proyecto Final:** Code in Place – Stanford University

---

## 📋 Descripción

Este proyecto implementa un simulador interactivo de mecánica celeste desarrollado en Python para estudiar el movimiento orbital de un satélite alrededor de la Tierra bajo el modelo de gravitación universal de Newton.

La evolución temporal del sistema se calcula mediante el método numérico de **Runge-Kutta de cuarto orden (RK4)**, permitiendo obtener trayectorias orbitales con mayor precisión que los métodos explícitos de primer orden como Euler.

El simulador incluye una interfaz gráfica interactiva basada en Matplotlib que permite modificar parámetros físicos en tiempo real y visualizar la respuesta dinámica del sistema.

## ✨ Características Principales

- Integración numérica mediante RK4
- Visualización tridimensional de la órbita
- Proyección bidimensional en el plano orbital
- Representación del potencial gravitatorio mediante mapas de contorno
- Cálculo en tiempo real de:
  - Posición
  - Velocidad
  - Aceleración centrípeta
  - Energía mecánica específica
- Clasificación automática del tipo de órbita
- Control interactivo mediante sliders:
  - Altura inicial
  - Velocidad inicial
  - Masa del cuerpo central
  - Factor de aceleración temporal
- Detección de colisión con la superficie terrestre

## 🎯 Parámetros Ajustables

| Parámetro         | Descripción                                     |
| ----------------- | ----------------------------------------------- |
| Altura inicial    | Distancia inicial sobre la superficie terrestre |
| Velocidad inicial | Velocidad tangencial inicial                    |
| Masa terrestre    | Masa del cuerpo central                         |
| Warp Tiempo       | Factor de aceleración de la simulación          |

## 📊 Visualizaciones

El simulador muestra tres paneles principales:

1. **Órbita 3D**: Trayectoria del satélite en el espacio tridimensional con representación de la Tierra
2. **Variables Dinámicas**: Gráficos de velocidad y aceleración vs tiempo
3. **Proyección 2D**: Vista orbital en el plano XY con contorno del campo de potencial gravitacional

## 🔧 Requisitos

- Python 3.10+
- NumPy
- Matplotlib

Instalación:

```bash
pip install numpy matplotlib
```

## � Ejecución

```bash
python satellite_simulator.py
```

## 📐 Fundamento Físico

El movimiento del satélite está gobernado por la Ley de Gravitación Universal:

```
F = -GMm/r³ * r
```

Dividiendo por la masa del satélite:

```
a = -GM/r³ * r
```

donde:

- **G** es la constante de gravitación universal
- **M** es la masa de la Tierra
- **r** es la distancia al centro terrestre

La energía mecánica específica del sistema viene dada por:

```
ε = v²/2 - GM/r
```

Su signo determina la naturaleza de la trayectoria:

| Energía           | Tipo de órbita      |
| ----------------- | ------------------- |
| ε < 0             | Elíptica o circular |
| ε = 0             | Parabólica          |
| ε > 0             | Hiperbólica         |

### Constantes Físicas

- G = 6.67430×10⁻¹¹ m³/(kg·s²)
- M_Tierra (default) = 5.972×10²⁴ kg
- R_Tierra = 6.371×10⁶ m

## 🔢 Método Numérico

El integrador RK4 evalúa cuatro aproximaciones intermedias por cada paso temporal:

```
k₁ = f(tₙ, yₙ)
k₂ = f(tₙ + h/2, yₙ + h/2 * k₁)
k₃ = f(tₙ + h/2, yₙ + h/2 * k₂)
k₄ = f(tₙ + h, yₙ + h * k₃)
```

La actualización final se obtiene mediante:

```
yₙ₊₁ = yₙ + h/6 * (k₁ + 2k₂ + 2k₃ + k₄)
```

Este método posee error local de orden O(h⁵) y error global de orden O(h⁴).

## 📁 Estructura del Proyecto

```
Satellite-Simulator-RK4/
│
├── satellite_simulator.py
├── README.md
└── assets/
```

## ⚠️ Limitaciones

Este simulador utiliza un modelo gravitatorio newtoniano idealizado:

- La Tierra se considera perfectamente esférica
- No se modela resistencia atmosférica
- No se consideran perturbaciones gravitatorias externas
- No se incluye relatividad general
- No se modelan maniobras de propulsión

Por tanto, el software está orientado principalmente a fines educativos y de visualización científica.

## 👤 Autor

**José Vinicio Jiménez Jiménez**

Proyecto final de simulación de satélite - EPN (Versión Integral RK4)

## 📄 Licencia

Proyecto desarrollado con fines académicos y educativos.

© José Vinicio Jiménez Jiménez  
Escuela Politécnica Nacional
