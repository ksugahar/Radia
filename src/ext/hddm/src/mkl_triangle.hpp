#pragma once

#include <mkl.h>

#ifdef HDDM_MKL_HAS_GEMMTR
#define hddm_zgemmt cblas_zgemmtr
#define hddm_dgemmt cblas_dgemmtr
#else
#define hddm_zgemmt cblas_zgemmt
#define hddm_dgemmt cblas_dgemmt
#endif
