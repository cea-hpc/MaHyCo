#!/bin/bash

#set -x

VERBOSE=false
btype="release"
ARC_BUILD_TYPE="Release"
LAUNCH_ARC_CTEST=false
MPI_ENABLE=ON

host=`hostname -d`
kernel=`uname -s`
archi=`uname -m`

# Print usage help
usage() {
    echo "Usage: $0 <PATH_TO_ARC_SRC> <PATH_TO_ARC_INSTALL> [-build=] [-suff=] [arc_tests] [-v] [-h]"
    echo "  <PATH_TO_ARC_SRC>     The path to your Arcane sources"
    echo "  <PATH_TO_ARC_INSTALL> The root of the path of your Arcane installation"
    echo "                        The tree structure will be :  PATH_TO_ARC_INSTALL/\$OS/\$BUILD_TYPE "
    echo "  -build                Build type (release, debug, check), release by default"
    echo "  -v                    Enable verbose mode"
    echo "  -h                    Show this help message"
    echo "  -arc_tests            Launch Arcane ctest after building (could be very long), deactivated by default"
    echo "  -acc                  Specify which kind of accelerator you want to use"
    echo "  -arch                 HIP architecture(s) for the build (e.g. gfx90a, gfx942)"
    echo "                        Default on Inti : gfx90a;gfx942. The arch is appended to the install dir name"
    echo "  -mpi=                 MPI support : on (default) or off. With on, the detected MPI version"
    echo "                        appears in the install dir name (mpi<version>) ; with off, no MPI and no mpi suffix"
    echo "  -suff                 Suffix to be added after the Arcane version number in the <PATH_TO_ARC_INSTALL> variable"
    echo "                        For instance, a hash commit."
    echo ""
    echo "This bash script is designed for Laptop computers and clusters from the CEA."
    echo "If you want to adapt it to a new archicture, please look at usage and adapt anything that is required."
    echo "At first, the hostname of your computer should be added to this script."
    echo "Then, verify your dependecies (most likely, the same you use for building Arcane)."
    exit 1
}

if [[ -z "${1}" || -z "${2}" ]]
then
  usage
fi

ARCANE_SRC_ROOT=`realpath -q ${1}`
ARCANE_INSTALL_ROOT=`realpath -q ${2}`
shift 2

for arg in $*
do
  case ${arg} in
    -build=*)
      btype=$(echo "${arg}" | cut -d= -f2)
      if [[ "${btype}" == "release" ]]
      then
        ARC_BUILD_TYPE="Release"
      elif [[ "${btype}" == "debug" ]]
      then
        ARC_BUILD_TYPE="Debug"
      elif [[ "${btype}" == "check" ]]
      then
        ARC_BUILD_TYPE="Check"
      else
        echo "-build= : ${btype} valeur inconnue. Valeurs autorisées : {release, debug, check}"
        exit 1
      fi
      shift 1
    ;;

    -v)
      VERBOSE=true
      CMAKE_VERBOSE_MAKEFILE=true
      shift 1
    ;;
    
    -h)
      shift 1
      usage
    ;;
    
    -arc_tests)
      LAUNCH_ARC_CTEST=true
      shift 1
    ;;
    
    -acc=*)
      ACC_MODE_SUFFIX="${arg#-acc=}"
      ACC_MODE_SUFFIX_PART="${ACC_MODE_SUFFIX:+_${ACC_MODE_SUFFIX}}"
      ARCANE_ACCELERATOR_MODE=${ACC_MODE_SUFFIX}
      shift 1
    ;;
    
    -acc=)
      echo "-acc= : nécessiste une chaine de caractère. Valeurs autorisées : {CUDA, ROCMHIP, SYCL}"
      exit 1
      shift 1
    ;;
    
    -suff=*)
      SUFFIX="${arg#-suff=}"
      SUFFIX_PART="${SUFFIX:+_${SUFFIX}}"
      shift 1
    ;;
    
    -suff=)
      echo "-suff= : nécessiste une chaine de caractère"
      exit 1
    ;;

    -arch=*)
      HIP_ARCHI="${arg#-arch=}"
      ARCH_SUFFIX_PART="_${HIP_ARCHI}"
      shift 1
    ;;

    -arch=)
      echo "-arch= : nécessiste une chaine de caractère. Valeurs autorisées : {gfx90a, gfx942, ...}"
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

ARCANE_VERSION=$(<${ARCANE_SRC_ROOT}/arcane/version)
if [[ -z "${ARCANE_VERSION}" ]]
then
  echo "File arcane/version couldn't be found in ${ARCANE_SRC_ROOT}. Please check where the Arcane project is located."
  exit 1
fi
if [ ${VERBOSE} == true ]; then
  echo "Arcane version is : " ${ARCANE_VERSION}
fi

# Version MPI utilisee pour le build : d'apres le module charge
# (LOADEDMODULES), sinon d'apres mpirun/mpiexec. Elle apparait dans le nom
# du prefix d'installation (remplace le "mpi417" qui etait en dur).
# Avec -mpi=off : build sans MPI, donc pas de suffixe _mpiXXX.
if [ "${MPI_ENABLE}" == "OFF" ]; then
  MPI_PART_SUFFIX=""
  echo "MPI desactive (-mpi=off) : pas de suffixe mpi dans le prefix d'install"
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
  MPI_PART="mpi${MPI_VERSION//./}"
  MPI_PART_SUFFIX="_${MPI_PART}"
  echo "MPI utilise : ${MPI_VERSION} (suffixe du prefix d'install : ${MPI_PART})"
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
    CCCOS="Rhel_8__x86_64"
    HIP_ARCHI="${HIP_ARCHI:-gfx90a;gfx942}"
  else
    echo "Architecture non reconnue "
    exit
  fi
  export CCCOS
  PRODUCTS_ROOT_BASE=/ccc/home/cont001/arcaneuser/arcaneuser/products
  PRODUCTS_ROOT=${PRODUCTS_ROOT_BASE}/${CCCOS}
  export PRODUCTS_ROOT_BASE
  export PRODUCTS_ROOT
  echo PRODUCTS_ROOT=${PRODUCTS_ROOT}
  DOTNET_PATH=${PRODUCTS_ROOT_BASE}/dotnet-${CCCARCH}/8.0.17
  NINJA_PATH=${PRODUCTS_ROOT_BASE}/rhel8-${CCCARCH}/ninja/1.10.2/bin
  PATH=${DOTNET_PATH}:${NINJA_PATH}:${PATH}
  export PATH
  
  _HWLOC_PATH="/ccc/products/hwloc-2.2.0/system/default"
  
  _TBB_PATH="/ccc/home/cont001/arcaneuser/arcaneuser/products/rhel8-${CCCARCH}/tbb/2021.5"
  _OTF2_PATH="/ccc/products/otf2-2.2/gcc--8.3.0__openmpi--4.0.1/default"
  _PARMETIS_PATH="/ccc/home/cont001/arcaneuser/arcaneuser/products/${CCCOS}/parmetis/4.0.3-ompi405"
  # NB : pas de googletest dans le prefix path — le produit rhel7 (archive
  # statique non-PIC) casse le linkage avec ld.lld (ROCm 7.14). Sans
  # GTEST_FOUND, les repertoires de tests ne sont pas ajoutes.
  COMMON_CMAKE_PREFIX_PATH="${_HWLOC_PATH};${_TBB_PATH};${_OTF2_PATH};${_PARMETIS_PATH}"
  export COMMON_CMAKE_PREFIX_PATH
  echo "COMMON_CMAKE_PREFIX_PATH=${COMMON_CMAKE_PREFIX_PATH}"
  _os_id=`grep '^ID=' /etc/os-release | cut -d'=' -f2 | tr -d '"'`
  if [ "${_os_id}" == "ubuntu" ]; then
    CCCOS_ARCANE="Ubuntu"
  else
    CCCOS_ARCANE="Rhel_`grep '^VERSION_ID=' /etc/os-release | cut -d'=' -f2 | tr -d '"' | cut -d'.' -f1`__${CCCARCH}"
  fi
  ARCANE_INSTALL_PREFIX=${ARCANE_INSTALL_ROOT}/arcane${ARCANE_VERSION}${SUFFIX_PART}_gcc123${ACC_MODE_SUFFIX_PART}${MPI_PART_SUFFIX}${ARCH_SUFFIX_PART}/${CCCOS_ARCANE}/${ARC_BUILD_TYPE}
  #module purge
  #module load cmake/3.26.4 c++/gcc/12 cuda/12.4 hdf5/1.14.3 mpi/openmpi/4.1.7
  MPI_LAUNCHER="/usr/bin/ccc_mprun"

else  

#########################
# Laptop configuration 
#########################
  CCCOS=$(echo "${kernel}"__"${archi}")
  export CCCOS
  CUDA_ARCHI=75
  ARCANE_INSTALL_PREFIX=${ARCANE_INSTALL_ROOT}/arcane${ARCANE_VERSION}${SUFFIX_PART}${ACC_MODE_SUFFIX_PART}/${CCCOS}/${ARC_BUILD_TYPE}
  MPI_LAUNCHER=`which mpiexec`
fi


if [ ${VERBOSE} == true ]; then
  echo "Arcane will be installed at : " ${ARCANE_INSTALL_PREFIX}
fi

if [ ! -d ${ARCANE_INSTALL_PREFIX} ]; then
  echo "Folder ${ARCANE_INSTALL_PREFIX} does not exist, creating it."
  mkdir -p ${ARCANE_INSTALL_PREFIX}
fi
cd ${ARCANE_INSTALL_PREFIX}
rm -rf   build
mkdir -p build
cd       build

if [ ${ARCANE_ACCELERATOR_MODE} == "ROCMHIP" ]; then
  # ROCM_ROOT : depuis l'environnement (module rocm), sinon container
  if [ -z "${ROCM_ROOT}" ]; then
    export ROCM_ROOT=/opt/rocm
  fi
  export CC=${ROCM_ROOT}/llvm/bin/clang
  export CXX=${ROCM_ROOT}/llvm/bin/clang++
  export CMAKE_HIP_COMPILER=${ROCM_ROOT}/bin/hipcc
fi



# Si on veut compiler en spécifiant directement le compilateur:
# -DCMAKE_CUDA_COMPILER=/ccc/products/nvhpc-21.7/system/default/Linux_x86_64/21.7/cuda/11.4/bin/nvcc

# On désactive le wrapper C# par défaut car il n'est pas utilisé sur inti.


if [ -n "${ARCANE_ACCELERATOR_MODE}"  ]; then
  if [ ${VERBOSE} == true ]; then
      echo "Cmake configuration line : "
      echo "
            cmake -S "${ARCANE_SRC_ROOT}" -B . 
                  -DCMAKE_INSTALL_PREFIX="${ARCANE_INSTALL_PREFIX}" 
                  -DCMAKE_PREFIX_PATH="${COMMON_CMAKE_PREFIX_PATH};${HYPRE_PREFIX};${ROCM_ROOT}" 
                  -DARCANE_ACCELERATOR_MODE="${ACC_MODE_SUFFIX}" 
                  -DARCANEFRAMEWORK_BUILD_COMPONENTS=Arcane 
                  -DCMAKE_DISABLE_FIND_PACKAGE_SWIG=TRUE 
                  -DCMAKE_DISABLE_FIND_PACKAGE_Parmetis=TRUE 
                  -DARCANE_BUILD_TYPE="${ARC_BUILD_TYPE}" 
                  -DCMAKE_HIP_ARCHITECTURES=${HIP_ARCHI} 
                  -DARCANE_CUSTOM_MPI_DRIVER="${MPI_LAUNCHER}" 
                  -DARCCORE_ENABLE_TBB=FALSE 
                  -DARCCORE_ENABLE_MPI=OFF 
                  "
  fi

  cmake -S "${ARCANE_SRC_ROOT}" -B . \
        -DCMAKE_INSTALL_PREFIX="${ARCANE_INSTALL_PREFIX}" \
        -DCMAKE_PREFIX_PATH="${COMMON_CMAKE_PREFIX_PATH};${HYPRE_PREFIX};${ROCM_ROOT}" \
        -DARCANE_ACCELERATOR_MODE="${ACC_MODE_SUFFIX}" \
        -DARCANEFRAMEWORK_BUILD_COMPONENTS=Arcane \
        -DCMAKE_DISABLE_FIND_PACKAGE_SWIG=TRUE \
        -DCMAKE_DISABLE_FIND_PACKAGE_Parmetis=TRUE \
        -DARCANE_BUILD_TYPE="${ARC_BUILD_TYPE}" \
        -DCMAKE_HIP_ARCHITECTURES=${HIP_ARCHI} \
        -DARCANE_CUSTOM_MPI_DRIVER="${MPI_LAUNCHER}" \
        -DARCCORE_ENABLE_TBB=TRUE \
        -DARCCORE_ENABLE_MPI=${MPI_ENABLE} \
        -DARCCORE_ENABLE_TESTS=FALSE \
        -DARCANE_ENABLE_TESTS=FALSE \
        $*

else
 
  if [ ${VERBOSE} == true ]; then
      echo "Cmake configuration line : "
      echo "
            cmake -S "${ARCANE_SRC_ROOT}" -B . \
                  -DCMAKE_INSTALL_PREFIX="${ARCANE_INSTALL_PREFIX}" \
                  -DCMAKE_PREFIX_PATH="${COMMON_CMAKE_PREFIX_PATH};${HYPRE_PREFIX}" \
                  -DARCANEFRAMEWORK_BUILD_COMPONENTS=Arcane \
                  -DCMAKE_DISABLE_FIND_PACKAGE_SWIG=TRUE \
                  -DARCANE_BUILD_TYPE="${ARC_BUILD_TYPE}" \
                  -DARCANE_CUSTOM_MPI_DRIVER="${MPI_LAUNCHER}" \
                  -DARCCORE_ENABLE_TBB=FALSE \
                  -DARCCORE_ENABLE_MPI=OFF \
                  $* "
  fi
  cmake -S "${ARCANE_SRC_ROOT}" -B . \
        -DCMAKE_INSTALL_PREFIX="${ARCANE_INSTALL_PREFIX}" \
        -DCMAKE_PREFIX_PATH="${COMMON_CMAKE_PREFIX_PATH};${HYPRE_PREFIX}" \
        -DARCANEFRAMEWORK_BUILD_COMPONENTS=Arcane \
        -DCMAKE_DISABLE_FIND_PACKAGE_SWIG=TRUE \
        -DARCANE_BUILD_TYPE="${ARC_BUILD_TYPE}" \
        -DARCANE_CUSTOM_MPI_DRIVER="${MPI_LAUNCHER}" \
        -DARCCORE_ENABLE_TBB=TRUE \
        -DARCCORE_ENABLE_MPI=${MPI_ENABLE} \
        -DARCCORE_ENABLE_TESTS=FALSE \
        -DARCANE_ENABLE_TESTS=FALSE \
        $*

fi

# Build
if [ "$host" == "c-inti.mg1.ccc.ocre.cea.fr" ]; then
  cmake --build . -- -j $(nproc)
else
  cmake --build . -- -j 8
fi

# Install
cmake --build . --target install

# Verifie que la lib runtime HIP a bien ete installee
if [ "${ARCANE_ACCELERATOR_MODE}" == "ROCMHIP" ]; then
  if [ ! -f "${ARCANE_INSTALL_PREFIX}/lib/libarccore_accelerator_hip_runtime.so" ]; then
    echo "ERREUR : libarccore_accelerator_hip_runtime.so absente de ${ARCANE_INSTALL_PREFIX}/lib — le build ou l'install Arcane a echoue."
    exit 1
  fi
  echo "OK : libarccore_accelerator_hip_runtime.so installee dans ${ARCANE_INSTALL_PREFIX}/lib"
fi

# Tests
if [ ${LAUNCH_ARC_CTEST} == true ]; then
  cmake --build . --target test
fi

