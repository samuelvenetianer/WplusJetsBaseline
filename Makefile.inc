# PYTHIA configuration file.
# Generated on Mon Aug 10 04:47:10 PM EDT 2026 with the following command:
# ./configure --prefix=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/pythia8-install --with-root=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/Root_Pack/install --with-hepmc2=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/HepMC2_Pack/install/ --with-lhapdf6=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/LHAPDF6-install/ --with-fastjet3=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/fastjet-install/

# Install directory prefixes.
PREFIX_BIN=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/pythia8-install/bin
PREFIX_INCLUDE=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/pythia8-install/include
PREFIX_LIB=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/pythia8-install/lib
PREFIX_SHARE=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/pythia8-install/share/Pythia8

# Compilation flags (see ./configure --help for further documentation).
CXX=g++
CXX_DTAGS=-Wl,--disable-new-dtags
CXX_COMMON=-O2 -std=c++11 -pedantic -W -Wall -Wshadow -fPIC
CXX_SHARED=-shared
CXX_SONAME=-Wl,-soname,
LIB_SUFFIX=.so
OBJ_COMMON=

EVTGEN_USE=false
EVTGEN_CONFIG=
EVTGEN_BIN=
EVTGEN_INCLUDE=
EVTGEN_LIB=

FASTJET3_USE=true
FASTJET3_CONFIG=fastjet-config
FASTJET3_BIN=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/fastjet-install/bin/
FASTJET3_INCLUDE=-I/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/fastjet-install/include
FASTJET3_LIB=-L/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/fastjet-install/lib -Wl,-rpath,/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/fastjet-install/lib -lfastjet

HEPMC2_USE=true
HEPMC2_CONFIG=
HEPMC2_BIN=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/HepMC2_Pack/install/
HEPMC2_INCLUDE=-I/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/HepMC2_Pack/install/include
HEPMC2_LIB=-L/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/HepMC2_Pack/install/lib -Wl,-rpath,/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/HepMC2_Pack/install/lib -lHepMC

HEPMC3_USE=false
HEPMC3_CONFIG=
HEPMC3_BIN=
HEPMC3_INCLUDE=
HEPMC3_LIB=

LHAPDF5_USE=false
LHAPDF5_CONFIG=
LHAPDF5_BIN=
LHAPDF5_INCLUDE=
LHAPDF5_LIB=

LHAPDF6_USE=true
LHAPDF6_CONFIG=lhapdf-config
LHAPDF6_BIN=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/LHAPDF6-install/bin/
LHAPDF6_INCLUDE=-I/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/LHAPDF6-install/include
LHAPDF6_LIB=-L/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/LHAPDF6-install/lib -Wl,-rpath,/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/LHAPDF6-install/lib -lLHAPDF

POWHEG_USE=false
POWHEG_CONFIG=
POWHEG_BIN=
POWHEG_INCLUDE=
POWHEG_LIB=

RIVET_USE=false
RIVET_CONFIG=
RIVET_BIN=
RIVET_INCLUDE=
RIVET_LIB=

YODA_USE=false
YODA_CONFIG=
YODA_BIN=
YODA_INCLUDE=
YODA_LIB=

ROOT_USE=true
ROOT_CONFIG=root-config
ROOT_BIN=/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/Root_Pack/install/bin/
ROOT_INCLUDE=-I/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/Root_Pack/install/include
ROOT_LIB=-L/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/Root_Pack/install/lib -Wl,-rpath,/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/Root_Pack/install/lib -lCore

GZIP_USE=false
GZIP_CONFIG=
GZIP_BIN=
GZIP_INCLUDE=
GZIP_LIB=

PYTHON_USE=false
PYTHON_CONFIG=
PYTHON_BIN=
PYTHON_INCLUDE=
PYTHON_LIB=

MG5MES_USE=false
MG5MES_CONFIG=
MG5MES_BIN=
MG5MES_INCLUDE=
MG5MES_LIB=

OPENMP_USE=false
OPENMP_CONFIG=
OPENMP_BIN=
OPENMP_INCLUDE=
OPENMP_LIB=

MPICH_USE=false
MPICH_CONFIG=
MPICH_BIN=
MPICH_INCLUDE=
MPICH_LIB=

HDF5_USE=false
HDF5_CONFIG=
HDF5_BIN=
HDF5_INCLUDE=
HDF5_LIB=

HIGHFIVE_USE=false
HIGHFIVE_CONFIG=
HIGHFIVE_BIN=
HIGHFIVE_INCLUDE=
HIGHFIVE_LIB=
