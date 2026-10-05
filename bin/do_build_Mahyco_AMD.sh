#!/bin/bash

#set -x 

VERBOSE=false
btype="release"
MHC_BUILD_TYPE="Release"
NVTX="TRUE"
CUDA_MODE="FALSE"
EXTRA_CMAKE_OPTS=""

host=`hostname -d`

# Print usage help
usage() {
    echo "Usage: $0 <PATH_TO_MHC_SRC> <PATH_TO_ARC_INSTALL> [-build=] [-v] [-h]"
    echo "  <PATH_TO_MHC_SRC>     The absolute path to your Mahyco sources"
    echo "  <PATH_TO_ARC_INSTALL> The root of the absolute path of your Arcane installation"
    echo "  -build=               Build type (release, debug, check), release by default"
    echo "  -nvtx=                Activate NVTX profiling, on by default"
    echo "  -acc=                 Want an installation of Arcane that support GPU accelerators"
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

    *)
      echo "${arg} : argument inconnu"
      usage
    ;;
  esac
done

#########################
# Inti Cluster configuration 
#########################
if [ "$host" == "c-inti.mg1.ccc.ocre.cea.fr" ]; then
  CCCARCH=`uname -m`
  if [ "${CCCARCH}" == "aarch64" ]; then
    echo "Probleme : archi en aarch64, les partitions AMD sont en x86_64"
    exit 1
  elif [ "${CCCARCH}" == "x86_64" ]; then
    CCCOS=`grep '^NAME=' /etc/os-release | cut -d'=' -f2 | tr -d '"'`
    HIP_ARCHI="gfx90a;gfx942"
  else
    echo "Architecture non reconnue "
    exit
  fi
  MPI_LAUNCHER="/usr/bin/ccc_mprun"
  BASETMPDIR_NONREG=${CCCSCRATCHDIR}
  # source ${MAHYCO_SRC_ROOT}/env_gcc12.3_cuda12.4_mpi4.1.7.sh
  if [ "${MHC_MODE_SUFFIX}" == "ROCMHIP" ]; then
    export ROCM_ROOT=/opt/rocm
    export CC=${ROCM_ROOT}/llvm/bin/clang
    export CXX=${ROCM_ROOT}/llvm/bin/clang++
    export CMAKE_HIP_COMPILER=${ROCM_ROOT}/bin/hipcc
    EXTRA_CMAKE_OPTS="-DCMAKE_C_COMPILER=${CC} -DCMAKE_CXX_COMPILER=${CXX} -DCMAKE_EXE_LINKER_FLAGS=\"-Wl,--disable-new-dtags\""
  fi
  
  # Chemins vers les dependances manuellement copiees pour le conteneur Ubuntu
  _GLIB_PATH="/ccc/home/cont001/ocre/meltzb/home_work/AMD/glib-2.0"
  _LIBXML2_PATH="/ccc/home/cont001/ocre/meltzb/home_work/AMD/libxml2"
  _PCRE_PATH="/ccc/home/cont001/ocre/meltzb/home_work/AMD/pcre"
  BUILD_RPATH="${_GLIB_PATH}/lib;${_LIBXML2_PATH}/lib;${_PCRE_PATH}/lib;${ARCANE_INSTALL_PATH}/${CCCOS}/${MHC_BUILD_TYPE}/lib"
  export LD_LIBRARY_PATH="${_GLIB_PATH}/lib:${_LIBXML2_PATH}/lib:${_PCRE_PATH}/lib:${LD_LIBRARY_PATH}"
  export PKG_CONFIG_PATH="${_GLIB_PATH}/lib/pkgconfig:${_LIBXML2_PATH}/lib/pkgconfig:${PKG_CONFIG_PATH}"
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

rm -rf   build_${CCCOS}${MHC_MODE_SUFFIX_PART}/${MHC_BUILD_TYPE}
mkdir -p build_${CCCOS}${MHC_MODE_SUFFIX_PART}/${MHC_BUILD_TYPE}
cd       build_${CCCOS}${MHC_MODE_SUFFIX_PART}/${MHC_BUILD_TYPE}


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

CMAKE="/ccc/home/cont001/arcaneuser/arcaneuser/products/linux-x86_64/cmake/3.21.5/bin/cmake "
${CMAKE} -DWANT_CUDA=FALSE \
         -DCMAKE_BUILD_TYPE=${MHC_BUILD_TYPE} \
         -DWANT_PROF_ACC=${NVTX} \
         -DArcane_ROOT=${ARCANE_INSTALL_PATH}/${CCCOS}/${MHC_BUILD_TYPE} \
         -DMPI_LAUNCHER=${MPI_LAUNCHER} \
         -DBASETMPDIR_NONREG=${BASETMPDIR_NONREG} \
         -DCMAKE_HIP_ARCHITECTURES=${HIP_ARCHI} \
         -DCMAKE_BUILD_RPATH="${BUILD_RPATH}" \
         -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
         ${EXTRA_CMAKE_OPTS} \
         ${MAHYCO_SRC_ROOT} $*

# Build
if [ "$host" == "c-inti.mg1.ccc.ocre.cea.fr" ]; then
  ${CMAKE} --build . -- -j 128
else
  cmake --build . -- -j 8
fi


# TEST 
cd src
cp ${MAHYCO_SRC_ROOT}/NONREGRESSION/CAS_BiSodCaseX/Donnees.arc .

if [ "$host" == "c-inti.mg1.ccc.ocre.cea.fr" ]; then
  # source ${MAHYCO_SRC_ROOT}/env_gcc12.3_cuda12.4_mpi4.1.7.sh
  if command -v ccc_mprun >/dev/null 2>&1; then
    ccc_mprun -n 1 -p gh200-bxi ./Mahyco Donnees.arc
  else
    echo "ccc_mprun non disponible, utilisation de mpiexec"
    mpiexec -n 1 ./Mahyco Donnees.arc
  fi
else
  mpiexec -n 1 ./Mahyco Donnees.arc
fi

