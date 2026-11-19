#!/bin/bash

#set -x 

VERBOSE=false
btype="release"
MHC_BUILD_TYPE="Release"
NVTX="TRUE"
CUDA_MODE="FALSE"
EXTRA_CMAKE_OPTS=""
MPI_ENABLE=ON

host=`hostname -d`

# Print usage help
usage() {
    echo "Usage: $0 <PATH_TO_MHC_SRC> <PATH_TO_ARC_INSTALL> [-build=] [-v] [-h]"
    echo "  <PATH_TO_MHC_SRC>     The absolute path to your Mahyco sources"
    echo "  <PATH_TO_ARC_INSTALL> The root of the absolute path of your Arcane installation"
    echo "  -build=               Build type (release, debug, check), release by default"
    echo "  -nvtx=                Activate NVTX profiling, on by default"
    echo "  -acc=                 Want an installation of Arcane that support GPU accelerators"
    echo "  -arch=                HIP architecture(s) for the build (e.g. gfx90a, gfx942)"
    echo "                        Default on Inti : gfx90a;gfx942. The arch is appended to the build dir name"
    echo "  -mpi=                 MPI support : on (default) or off. With off, no MPI coherence check with the Arcane install"
    echo "  -v                    Enable verbose mode"
    echo "  -h                    Show this help message"
    exit 1
}

if [[ -z "${1}" || -z "${2}" ]]
then
  usage
fi

MAHYCO_SRC_ROOT=`realpath -q ${1}`
ARCANE_INSTALL_PATH=`realpath -q ${2}`
shift 2


for arg in $*
do
  case ${arg} in
    -build=*)
      btype=$(echo "${arg}" | cut -d= -f2)
      if [[ "${btype}" == "release" ]]
      then
        MHC_BUILD_TYPE="Release"
      elif [[ "${btype}" == "debug" ]]
      then
        MHC_BUILD_TYPE="Debug"
      elif [[ "${btype}" == "check" ]]
      then
        MHC_BUILD_TYPE="Check"
      else
        echo "-build= : ${btype} valeur inconnue. Valeurs autorisées : {release, debug, check}"
        exit 1
      fi
      shift 1
    ;;
    
    -nvtx=*)
      nvtx=$(echo "${arg}" | cut -d= -f2)
      if [[ "${nvtx}" == "on" ]]
      then
        NVTX="TRUE"
      elif [[ "${nvtx}" == "off" ]]
      then
        NVTX="FALSE"
      else
        echo "-nvtx= : ${vnvtx} valeur inconnue. Valeurs autorisées : {on, off}"
        exit 1
      fi
      shift 1
    ;;

    -v|--verbose)
      VERBOSE=true
      CMAKE_VERBOSE_MAKEFILE=true
      shift 1
    ;;
    
    -h|--help)
      shift 1
      usage
    ;; 
    
    -acc=*)
      MHC_MODE_SUFFIX="${arg#-acc=}"
      MHC_MODE_SUFFIX_PART="${MHC_MODE_SUFFIX:+_${MHC_MODE_SUFFIX}}"
      ACC_MODE="TRUE"
      shift 1
    ;;
    
    -acc=)
      echo "-acc= : nécessiste une chaine de caractère : {CUDA, ROCMHIP}"
      exit 1
    ;;

    -arch=*)
      HIP_ARCHI="${arg#-arch=}"
      ARCH_SUFFIX_PART="_${HIP_ARCHI}"
      shift 1
    ;;

    -arch=)
      echo "-arch= : nécessiste une chaine de caractère : {gfx90a, gfx942, ...}"
      exit 1
    ;;

    -mpi=*)
      _mpi_opt=$(echo "${arg}" | cut -d= -f2)
      if [[ "${_mpi_opt}" == "on" ]]; then
        MPI_ENABLE=ON
      elif [[ "${_mpi_opt}" == "off" ]]; then
        MPI_ENABLE=OFF
      else
        echo "-mpi= : ${_mpi_opt} valeur inconnue. Valeurs autorisées : {on, off}"
        exit 1
      fi
      shift 1
    ;;

    -mpi=)
      echo "-mpi= : nécessite une valeur. Valeurs autorisées : {on, off}"
      exit 1
    ;;

    *)
      echo "${arg} : argument inconnu"
      usage
    ;;
  esac
done

# Version MPI utilisee pour le build : d'apres le module charge
# (LOADEDMODULES), sinon d'apres mpirun/mpiexec — affichee pour tracer le
# build ; l'install Arcane utilisee doit avoir ete compilee avec la meme.
# Avec -mpi=off : build sans MPI, pas de controle de coherence.
if [ "${MPI_ENABLE}" == "OFF" ]; then
  echo "MPI desactive (-mpi=off) : pas de controle de coherence MPI avec l'install Arcane"
else
  MPI_VERSION=$(echo "${LOADEDMODULES}" | tr ':' '\n' | grep -E '^mpi/' | sed -e 's|^.*/||')
  if [ -z "${MPI_VERSION}" ]; then
    MPI_VERSION=$(mpirun --version 2>/dev/null | grep -m1 -oE '[0-9]+(\.[0-9]+)+')
  fi
  if [ -z "${MPI_VERSION}" ]; then
    MPI_VERSION=$(mpiexec --version 2>/dev/null | grep -m1 -oE '[0-9]+(\.[0-9]+)+')
  fi
  if [ -z "${MPI_VERSION}" ]; then
    echo "ERREUR : version MPI non detectee (ni module mpi charge, ni mpirun/mpiexec dans le PATH)."
    echo "         Chargez le module MPI (ex: module load mpi/openmpi/4.1.8.4) avant de lancer le build."
    exit 1
  fi
  echo "MPI utilise : ${MPI_VERSION}"
  _arc_mpi=$(echo "${ARCANE_INSTALL_PATH}" | grep -oE '_mpi[0-9]+' | sed 's/_mpi//' | tail -1)
  if [ -n "${_arc_mpi}" ] && [ "${_arc_mpi}" != "${MPI_VERSION//./}" ]; then
    echo "ATTENTION : MPI detecte ${MPI_VERSION}, mais l'install Arcane (${ARCANE_INSTALL_PATH}) semble construite avec mpi${_arc_mpi}."
  fi
fi

#########################
# Inti Cluster configuration
#########################
if [ "$host" == "c-inti.mg1.ccc.ocre.cea.fr" ]; then
  CCCARCH=`uname -m`
  if [ "${CCCARCH}" == "aarch64" ]; then
    echo "Probleme : archi en aarch64, les partitions AMD sont en x86_64"
    exit 1
  elif [ "${CCCARCH}" == "x86_64" ]; then
    _os_id=`grep '^ID=' /etc/os-release | cut -d'=' -f2 | tr -d '"'`
    if [ "${_os_id}" == "ubuntu" ]; then
      CCCOS="Ubuntu"
    else
      CCCOS="Rhel_`grep '^VERSION_ID=' /etc/os-release | cut -d'=' -f2 | tr -d '"' | cut -d'.' -f1`__${CCCARCH}"
    fi
    HIP_ARCHI="${HIP_ARCHI:-gfx90a;gfx942}"
  else
    echo "Architecture non reconnue "
    exit
  fi
  MPI_LAUNCHER="/usr/bin/ccc_mprun"
  BASETMPDIR_NONREG=${CCCSCRATCHDIR}
  # source ${MAHYCO_SRC_ROOT}/env_gcc12.3_cuda12.4_mpi4.1.7.sh
  if [ "${MHC_MODE_SUFFIX}" == "ROCMHIP" ]; then
    # ROCM_ROOT : depuis l'environnement (module rocm), sinon container
    if [ -z "${ROCM_ROOT}" ]; then
      export ROCM_ROOT=/opt/rocm
    fi
    export CC=${ROCM_ROOT}/llvm/bin/clang
    export CXX=${ROCM_ROOT}/llvm/bin/clang++
    export CMAKE_HIP_COMPILER=${ROCM_ROOT}/bin/hipcc
    EXTRA_CMAKE_OPTS="-DCMAKE_C_COMPILER=${CC} -DCMAKE_CXX_COMPILER=${CXX} -DCMAKE_EXE_LINKER_FLAGS=\"-Wl,--disable-new-dtags\""
  fi
  
#########################
# Laptop configuration 
#########################
else  
  kernel=`uname -s`
  archi=`uname -m`
  CCCOS=$(echo "${kernel}"__"${archi}")
  CUDA_ARCHI=75
  MPI_LAUNCHER=`which mpiexec`
  BASETMPDIR_NONREG="/tmp"
fi


 if [[ "${ACC_MODE}" == "TRUE" && ! -f "${ARCANE_INSTALL_PATH}/${CCCOS}/${MHC_BUILD_TYPE}/lib/libarccore_accelerator_hip_runtime.so" ]]; then
   echo "Lib libarccore_accelerator_hip_runtime.so couldn't be found in ${ARCANE_INSTALL_PATH}. You will not be able to launch Mahyco with support of AMD GPUs."
   echo "Please recompile Arcane with support of AMD GPUs."
   exit 1
 fi

rm -rf   build_${CCCOS}${MHC_MODE_SUFFIX_PART}${ARCH_SUFFIX_PART}/${MHC_BUILD_TYPE}
mkdir -p build_${CCCOS}${MHC_MODE_SUFFIX_PART}${ARCH_SUFFIX_PART}/${MHC_BUILD_TYPE}
cd       build_${CCCOS}${MHC_MODE_SUFFIX_PART}${ARCH_SUFFIX_PART}/${MHC_BUILD_TYPE}


if [ ${VERBOSE} == true ]; then
  echo "Cmake configuration line : "
  echo " "
  echo "cmake  -DWANT_CUDA=${ACC_MODE} "
  echo "       -DCMAKE_BUILD_TYPE=${MHC_BUILD_TYPE} "
  echo "       -DWANT_PROF_ACC=${NVTX} "
  echo "       -DArcane_ROOT=${ARCANE_INSTALL_PATH}/${CCCOS}/${MHC_BUILD_TYPE} "
  echo "       -DMPI_LAUNCHER=${MPI_LAUNCHER} "
  echo "       -DBASETMPDIR_NONREG=${BASETMPDIR_NONREG} "
  echo "       -DCMAKE_HIP_ARCHITECTURES=${HIP_ARCHI} "
  echo "       ${MAHYCO_SRC_ROOT} $*"
fi

CMAKE="$(command -v cmake || echo /ccc/home/cont001/arcaneuser/arcaneuser/products/linux-x86_64/cmake/3.21.5/bin/cmake)"
${CMAKE} -DWANT_CUDA=FALSE \
         -DCMAKE_BUILD_TYPE=${MHC_BUILD_TYPE} \
         -DWANT_PROF_ACC=${NVTX} \
         -DArcane_ROOT=${ARCANE_INSTALL_PATH}/${CCCOS}/${MHC_BUILD_TYPE} \
         -DMPI_LAUNCHER=${MPI_LAUNCHER} \
         -DBASETMPDIR_NONREG=${BASETMPDIR_NONREG} \
         -DCMAKE_HIP_ARCHITECTURES=${HIP_ARCHI} \
         -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
         ${EXTRA_CMAKE_OPTS} \
         ${MAHYCO_SRC_ROOT} $*

# Build
if [ "$host" == "c-inti.mg1.ccc.ocre.cea.fr" ]; then
  ${CMAKE} --build . -- -j $(nproc)
else
  cmake --build . -- -j 8
fi


# TEST 
cd src
cp ${MAHYCO_SRC_ROOT}/NONREGRESSION/CAS_BiSodCaseX/Donnees.arc .

if [ "$host" == "c-inti.mg1.ccc.ocre.cea.fr" ]; then
  # source ${MAHYCO_SRC_ROOT}/env_gcc12.3_cuda12.4_mpi4.1.7.sh
  if [ "${MHC_MODE_SUFFIX}" == "ROCMHIP" ]; then
    # Deja sur le noeud GPU (build lance via ccc_mprun) : lancement via
    # mpirun (le lancement direct echoue : MPI_Init singleton KO avec
    # OpenMPI 4.1.8.4 sur les noeuds CCC)
    if [ "${MPI_ENABLE}" == "ON" ]; then
      mpirun -np 1 ./Mahyco -A,AcceleratorRuntime=hip -A,MaxIteration=2 Donnees.arc
    else
      # Sans MPI, pas besoin de lanceur
      ./Mahyco -A,AcceleratorRuntime=hip -A,MaxIteration=2 Donnees.arc
    fi
  elif command -v ccc_mprun >/dev/null 2>&1; then
    ccc_mprun -n 1 -p gh200-bxi ./Mahyco Donnees.arc
  else
    echo "ccc_mprun non disponible, utilisation de mpiexec"
    mpiexec -n 1 ./Mahyco Donnees.arc
  fi
else
  mpiexec -n 1 ./Mahyco Donnees.arc
fi

