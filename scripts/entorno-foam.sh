# Entorno OpenFOAM 13 sin cargar etc/bashrc (se cuelga en esta máquina).
export WM_PROJECT=OpenFOAM
export WM_PROJECT_VERSION=13
export WM_PROJECT_DIR=/opt/openfoam13
export FOAM_ETC=/opt/openfoam13/etc
export PATH=/opt/openfoam13/platforms/linux64GccDPInt32Opt/bin:$PATH
export LD_LIBRARY_PATH=/opt/openfoam13/platforms/linux64GccDPInt32Opt/lib:/opt/openfoam13/platforms/linux64GccDPInt32Opt/lib/openmpi-system:/opt/openfoam13/platforms/linux64GccDPInt32Opt/lib/dummy
export MPI_BUFFER_SIZE=20000000
export WM_OPTIONS=linux64GccDPInt32Opt
export WM_ARCH=linux64
export WM_COMPILER=Gcc
export WM_PRECISION_OPTION=DP
export WM_LABEL_SIZE=32
export WM_COMPILE_OPTION=Opt
export FOAM_LIBBIN=/opt/openfoam13/platforms/linux64GccDPInt32Opt/lib
export FOAM_APPBIN=/opt/openfoam13/platforms/linux64GccDPInt32Opt/bin
