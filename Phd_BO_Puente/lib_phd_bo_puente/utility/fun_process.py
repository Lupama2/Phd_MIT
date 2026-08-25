import fileinput
import re
import json
import unittest
import subprocess
import time
import os
import glob
import shutil
import subprocess
import time


def pablito_executable(folder_exec):

    exe_path = os.path.join(folder_exec, "pablito")
    exe_path_windows = exe_path + ".exe"

    if os.path.exists(exe_path_windows):
        return exe_path_windows

    return exe_path


def modify_file(filename, old_line, new_line):
    """
    Modifica una línea específica en un archivo.
    
    Parámetros:
        filename (str): Nombre del archivo a modificar.
        old_line (str): Línea que se debe reemplazar.
        new_line (str): Nueva línea con la cual se reemplazará la antigua.
    
    Ejemplo de uso:
        modify_file("PSULSOAR.CPP", "   Tinf=293.15; //Liquid temperature far from bubble [K]", "   Tinf=250.15; //Liquid temperature far from bubble [K]")
    """
    with fileinput.input(filename, inplace=True) as file:
        for line in file:
            print(line.replace(old_line, new_line), end='')


def delete_trash_files(folder):
    '''
    Elimina archivos con terminación.exe y .obj

    folder = "../lib/puente"
    
    '''

    # Obtener la ruta absoluta del directorio
    ruta_completa = os.path.abspath(folder)

    # Buscar y eliminar archivos con extensión .exe y .obj. También elimino todos los archivos con extensión .dat, salvo aquel llamado ruta_completa/res6.dat
    for extension in ["*.exe", "*.obj", "*.dat"]:
        archivos = glob.glob(os.path.join(ruta_completa, extension))  # Buscar archivos
        for archivo in archivos:
            if archivo != os.path.join(ruta_completa, "res6.dat") and archivo != os.path.join(ruta_completa, "res8.dat") and archivo != os.path.join(ruta_completa, "res9.dat"):
                try:
                    os.remove(archivo)
                    print(f"Archivo eliminado: {archivo}")
                except Exception as e:
                    print(f"Error al eliminar {archivo}: {e}")
   

    return


def delete_folder(folder):
    '''
    Elimina una carpeta y su contenido.

    folder = "../lib/puente"
    
    '''
    try:
        shutil.rmtree(folder)
        print(f"Carpeta eliminada: {folder}")
    except Exception as e:
        print(f"Error al eliminar la carpeta: {e}")
    return


def move_folders(origen, destino):
    """
    Mueve una carpeta de origen a un destino. IMPORTANTE: Las direcciones tienen que ser absolutas y escritas con "/" en lugar de "\".

    origen = 'C:/Users/CABLCB/Desktop/Pablo/GitHub/Phd_BO_Cav_Sophisticated/src/move_this_folder'
    destino = 'E:/PabloBackup' 
    
    """

    # if os.path.exists(destino):
    #     raise FileExistsError("Peligro. Se están sobreescribiendo los archivos")

    shutil.move(origen, destino)

    pass

def compile_and_execute(folder_exec, json_file, outdir, prefix):

    try:
        exe_path = pablito_executable(folder_exec)
        print(exe_path, json_file, outdir, prefix)

        subprocess.run(
        [exe_path, json_file, outdir, prefix],
        check=True
    )
    except subprocess.CalledProcessError as e:
        print(f"Error al ejecutar el programa: {e}")
        return

    time.sleep(1)

    # Simular Enter en cmd
    # subprocess.run("echo.", shell=True)


def compile_and_execute_parallel(folder_exec, json_file, outdir, prefix):

    exe_path = pablito_executable(folder_exec)

    try:
        print(exe_path, json_file, outdir, prefix)

        proc = subprocess.Popen(
            [exe_path, json_file, outdir, prefix]
        )

    except Exception as e:
        print(f"Error al ejecutar el programa: {e}")
        return None, None


def compile_and_execute_parallel_pruning(folder_exec, json_file, outdir, prefix):
    #Hace pruning una vez llegado al máximo de temperatura
        
    import subprocess
    import time
    import os
    from math import inf, isfinite

    exe_path = pablito_executable(folder_exec)
    output_file = os.path.join(outdir, "res6.dat")

    # Remove old file from previous runs
    if os.path.exists(output_file):
        os.remove(output_file)

    try:
        print(exe_path, json_file, outdir, prefix)

        proc = subprocess.Popen(
            [exe_path, json_file, outdir, prefix]
        )

    except Exception as e:
        print(f"Error al ejecutar el programa: {e}")
        return None, None

    Tmax = -inf
    t_at_Tmax = None

    rel_tol = 1e-3          # 0.1% below the max counts as a drop
    n_below_stop = 20       # require many consecutive points below the max
    max_same_time_repeats = 500
    poll_interval = 0.2
    startup_timeout = 50
    LEFT_LIMIT = 30e-6   # Ignore data before this time to avoid false peaks

    below_count = 0
    same_t_repeats = 0
    last_t = None
    last_position = 0
    stalled_time_detected = False

    # Wait for file creation
    t0 = time.time()
    while not os.path.exists(output_file):
        if proc.poll() is not None:
            print("El proceso terminó antes de crear res6.dat")
            return None, None

        if time.time() - t0 > startup_timeout:
            proc.kill()
            print("Timeout esperando res6.dat")
            return None, None

        time.sleep(0.1)

    try:
        with open(output_file, "r") as f:
            while True:
                f.seek(last_position)
                new_data = False

                while True:
                    line = f.readline()
                    if not line:
                        break

                    new_data = True
                    last_position = f.tell()

                    line = line.strip()
                    if not line:
                        continue

                    parts = line.split()

                    # Skip header or malformed lines
                    try:
                        t = float(parts[0])
                        T = float(parts[4])   # <-- temperature
                    except (ValueError, IndexError):
                        continue

                    # Skip non-finite values to avoid poisoning the pruning logic
                    if not isfinite(t) or not isfinite(T):
                        continue

                    # Stop if time gets stuck repeating too many times
                    if last_t is not None and t == last_t:
                        same_t_repeats += 1
                    else:
                        same_t_repeats = 1
                    last_t = t

                    if same_t_repeats >= max_same_time_repeats:
                        print(f"Time stalled at t={t} ({same_t_repeats} repeats) -> stopping simulation")
                        proc.terminate()
                        stalled_time_detected = True
                        break

                    # 🚫 Ignore early times
                    if t < LEFT_LIMIT:
                        continue

                    # ✅ Start detection only after LEFT_LIMIT
                    if T > Tmax:
                        Tmax = T
                        t_at_Tmax = t
                        below_count = 0
                    elif T < Tmax * (1 - rel_tol):
                        below_count += 1
                    else:
                        below_count = 0

                    if below_count >= n_below_stop:
                        print("Peak detected -> stopping simulation")
                        proc.terminate()
                        break

                if below_count >= n_below_stop:
                    break
                if stalled_time_detected:
                    break

                if proc.poll() is not None:
                    print("El proceso terminó solo")
                    break

                if not new_data:
                    time.sleep(poll_interval)

        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()

    finally:
        if proc.poll() is None:
            proc.kill()

    print(f"Tmax = {Tmax}, t_at_Tmax = {t_at_Tmax}")
    return Tmax, t_at_Tmax
