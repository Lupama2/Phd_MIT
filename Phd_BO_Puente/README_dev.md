# Phd-BO-Puente
Evolution of a cavtiation bubble given by Puente's model


Resumo a continuación el funcionamiento del código de Puente. El código está escrito en C++ empleando el Builder 6 de Borland. Tiene 6 archivos principales:
. ecdiff.cpp: Aquí se define la ecuación diferencial temporal
. FUNCTIONS.cpp: Aquí se definen funciones básicas
. PSULSO.CPP: Aquí se definen los parámetros del modelo
. Rkqc.cpp: Aquí se define el método numérico llamado rkqc
. rk4.cpp: Aquí se define el método numérico RK4
. sbsl.cpp: Este es el archivo principal que computa la dinámica de la burbuja de cavitación

Además, hay otros archivos generados por Borland, archivos con terminación .m que parece ser de matlab y no sé qué hacen, archivos duplicados de los 6 mencionados con terminación .~CPP en lugar de .cpp, archivos .obj que se generan al compilar el código y, por último, archivos .dat que contienen los resultados/output de la evolución. También está el file PulWild.brp desde el que se ejecuta la interfaz de Borland y nos permite compilar y ejecutar el código.

Nota: El directorio en el que se encuentra el código no debe tener guión medio!!

Para ejecutar el código desde la cmd usando CMake

``` bash
mkdir build && cd build
cmake -G "MinGW Makefiles" ..
mingw32-make
pablito
```

En teoría, en el cluster con Linux se haría de la siguiente forma
``` bash
module purge
module load gcc/14.1.0-gcc-11.1.0-w3mausq cmake
mkdir build && cd build
cmake ..
make
./pablito
```
Sobre el código anterior se creó una librería de python para compilar y ejecutar el código de Puente

Para generar el file requirements.txt usar el comando
``` bash
pip freeze > requirements.txt
``` 

Es necesario eliminar el paquete phd-bo-bunkinchehade de requirements.txt para evitar un bug

Para instalar la librería usar
``` bash
pip install -e .
``` 
En cluster
``` bash
pip install -e . --no-build-isolation --no-deps
``` 
Esto permite que si hago un cambio en la librería, puedo volverla a instalar. En la reinstalación solo se instalarán los cambios respecto a la versión previa.