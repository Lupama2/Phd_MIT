# Phd-BO-Puente

Simula la evolucion temporal de una burbuja de cavitacion con el modelo original de Puente (C++), y expone un wrapper Python para lanzar simulaciones y analizar resultados.

## Requisitos rapidos
- CMake >= 3.5 y un compilador C++ (MinGW en Windows, GCC/Clang en Linux).
- Python 3.10+ con pip.
- Evitar guiones en la ruta del proyecto (el build de Borland fallaba con -).

## 1) Compilar el codigo C++
El CMake esta en lib_phd_bo_puente/puente_original/ y genera el ejecutable pablito dentro de uild/.

### Windows (MinGW)
`ash
cd lib_phd_bo_puente/puente_original
mkdir -p build && cd build
cmake -G "MinGW Makefiles" ..
mingw32-make
# ejecutable generado: build/pablito.exe
`

### Linux
`ash
cd lib_phd_bo_puente/puente_original
mkdir -p build && cd build
cmake ..
make
# ejecutable generado: build/pablito
`

## 2) Instalar dependencias de Python
`ash
python -m pip install -r requirements.txt
`
Nota: borra la linea del paquete phd-bo-bunkinchehade si aparece en 
requirements.txt (causa un bug).

Para usar el wrapper de forma editable mientras desarrollas:
`ash
python -m pip install -e .
`
En entornos de cluster donde no quieras build de aislamientos:
`ash
python -m pip install -e . --no-build-isolation --no-deps
`

## 3) Ejecutar el ejemplo examples/example_evolution.py
Asegurate de haber compilado antes (el script busca lib_phd_bo_puente/puente_original/build/pablito). Luego:
`ash
python examples/example_evolution.py
`
El script escribe los parametros usados en data/outputs/examples/puente_control_parameters.json, ejecuta pablito, y luego calcula la temperatura maxima con identify_T_max. Los resultados quedan en data/outputs/examples/.

## Estructura minima del proyecto
- lib_phd_bo_puente/puente_original/: fuente C++ y CMakeLists.txt.
- lib_phd_bo_puente/functions/: funciones Python de alto nivel.
- examples/: scripts de ejemplo (example_evolution.py, etc.).
- data/inputs/: mapas de parametros; data/outputs/: resultados.
