from setuptools import setup, find_namespace_packages

# Leer requirements.txt y separar paquetes de Conda
conda_packages = []
pip_packages = []

with open("requirements.txt") as f:
    for line in f:
        pkg = line.strip()
        if "::" in pkg:  # Paquetes específicos de Conda tienen "::"
            conda_packages.append(pkg)
        else:
            pip_packages.append(pkg)

print(f"pip_packages: {pip_packages}")

# Mostrar advertencia si hay paquetes de Conda
if conda_packages:
    print("\n Advertencia: Algunos paquetes deben instalarse manualmente con Conda antes de usar esta librería:")
    print("   Ejecuta el siguiente comando antes de instalar la librería:")
    print(f"   conda install {' '.join(conda_packages)}\n")


setup(
    name="lib_phd_bo_puente",
    version="0.1.0",
    # package_dir={"": "lib_phd_bo_puente"},
    packages=find_namespace_packages(where="lib_phd_bo_puente"),
    install_requires=pip_packages,  # Usa la lista generada desde requirements.txt
    author="Pablo Chehade",
    author_email="pablo.chehade.villalba@gmail.com",
    description="Ver README",
    long_description=open("README.md").read(),
    long_description_content_type="text/markdown",
    url="https://github.com/Lupama2/Phd-BO-Puente",
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
    ],
    python_requires=">=3.6",
)
