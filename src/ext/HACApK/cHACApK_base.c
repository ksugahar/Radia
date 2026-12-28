/*
!=====================================================================*
!                                                                     *
!   Software Name : HACApK                                            *
!         Version : 1.3.0                                             *
!                                                                     *
!   License                                                           *
!     This file is part of HACApK.                                    *
!     HACApK is a free software, you can use it under the terms       *
!     of The MIT License (MIT). See LICENSE file and User's guide     *
!     for more details.                                               *
!                                                                     *
!   ppOpen-HPC project:                                               *
!     Open Source Infrastructure for Development and Execution of     *
!     Large-Scale Scientific Applications on Post-Peta-Scale          *
!     Supercomputers with Automatic Tuning (AT).                      *
!                                                                     *
!   Sponsorship:                                                      *
!     Japan Science and Technology Agency (JST), Basic Research       *
!     Programs: CREST, Development of System Software Technologies    *
!     for post-Peta Scale High Performance Computing.                 *
!                                                                     *
!   Copyright (c) 2015 <Akihiro Ida and Takeshi Iwashita>             *
!                                                                     *
!=====================================================================*
!C**************************************************************************
!C  This file includes basic routines for H-matrices
!C  created by Akihiro Ida at Kyoto University on May 2012
!C  added functions related to ACA+ to HACApK1.0.0 on Nov. 2016
!C  corrected the allocation for st_ctl%lthr on Nov. 2016
!C  added a function related to HACApK_view to HACApK1.1.0 on May 2017
!C  added a function related to writing H-matrix to HACApK1.2.0 on May 2017
!C  added functions related to Block clustering to HACApK1.2.0 on May 2017
!C  translated to C language by Akihiro Ida and Kazuya Goto
!C**************************************************************************
*/
#include "../../core/rad_blas.h"
/* Provider declarations remain local to this C TU (no NGSolve headers). */
#if defined(RADIA_BLAS_MKL)
#include <mkl_lapack.h>
#define RADIA_LAPACK_GESVD dgesvd_
#elif defined(RADIA_BLAS_NVPL)
#include <nvpl_lapack.h>
#define RADIA_LAPACK_GESVD NVPL_LAPACK_dgesvd
#endif
#include "cHACApK_base.h"
#include "cHACApK_calc_entry_ij.h"
#include "cHACApK_dense_leaf_sink.h"
#include "cHACApK_lib.h"
#include "cHACApK_pca_cluster.h"   /* PCA cluster split for flat meshes */
#include "hacapk_log.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "mpi_stub.h"

#include "rad_hacapk_parallel.h"

/* Windows defines min/max as macros - undefine to avoid conflicts */
#ifdef min
#undef min
#endif
#ifdef max
#undef max
#endif

/* Symmetric-fill mode (opt-in, default OFF): when set, the leaf fill SKIPS every strictly-lower leaf
 * (nstrtl > nstrtt) -- HACApK_matvec_sym_wrapper never reads them (it mirrors the upper triangle), so for
 * a manager whose applies all route through the symmetric matvec (the HDiv charge Gram) their ACA/dense
 * fill is pure waste (~half the build time and leaf memory).  A matrix built this way MUST only be applied
 * through matvec_sym: the owning manager is responsible for routing plain matvec/matvec_transpose to it
 * (RadHACApKChargeGram does).  Set around ONE build and reset after; not safe across CONCURRENT builds
 * (builds are serial at the Radia API level -- BuildHMatrix stands up its own TaskManager region). */
static volatile int g_sym_fill = 0;
void cHACApK_set_sym_fill(int flag) { g_sym_fill = flag; }

/* Optional factorization of an admissible leaf; returns the rank, or -1 to use ACA on the entries. Set and
 * cleared by the owner around one build, like cHACApK_set_sym_fill. */
static cHACApK_lowrank_callback cHACApK_lowrank_block = NULL;
static void *cHACApK_lowrank_context = NULL;
void cHACApK_set_lowrank_block(cHACApK_lowrank_callback callback, void *context) {
  cHACApK_lowrank_block = callback;
  cHACApK_lowrank_context = context;
}

#ifndef RAD_HACAPK_BATCH_ENTRIES
cHACApK_index_set_callback cHACApK_index_set_entries = NULL;
void *cHACApK_index_set_context = NULL;

void cHACApK_set_index_set_entries(cHACApK_index_set_callback callback, void *context) {
  cHACApK_index_set_entries = callback;
  cHACApK_index_set_context = context;
}
#endif

/* Per-point support radius for the cluster bounding boxes (original 0-based point order; NULL = none).
 * Extended sources (charge modes co-located at their host centroid) otherwise look like points to the
 * box-gap admissibility, which declared blocks between TOUCHING hosts admissible and let ACA+ stop at
 * rank 5 on a block whose true quadratic was 2.9x larger (Radia HEX charge Gram, 2026-09-05). */
static const double* g_point_radius = NULL;
static const double* g_element_bounds = NULL;
void cHACApK_set_element_bounds(const double* bounds) { g_element_bounds = bounds; }
int cHACApK_has_element_bounds(void) { return g_element_bounds != NULL; }
void cHACApK_set_point_radius(const double* radius) { g_point_radius = radius; }

//***min
static int min(
  int i1,
  int i2)
{
  return i1<i2 ? i1 : i2;
}

//***max
static int max(
  int i1,
  int i2)
{
  return i1>i2 ? i1 : i2;
}


//***cHACApK_RRQR
int cHACApK_RRQR(
  double *zaa, // zaa(ndl,kmax)
  double *zab, // zab(ndt,kmax)
  double *param,
  int ndl,
  int ndt,
  int nstrtl,
  int nstrtt,
  int *lod,
  int i_bemv,
  int kmax,
  double eps,
  double znrmmat,
  double pRRQR_EPS)
{
  double *tau, *work = NULL, work1[1];
  double *waa;
  int *jpvt;
  int kmin,kRRQR,nn,lwork,lda,il,it,ill,itt,info;
  double zzz;

  kmin=param[64];
  kRRQR=0;

  nn=min(ndl,ndt);
  lda=ndl;
  waa = (double *) calloc(lda*ndt,sizeof(double));
  jpvt = (int *) calloc(ndt,sizeof(int));
  tau = (double *) calloc(nn,sizeof(double));
  if(waa==NULL || jpvt==NULL || tau==NULL) {
    fprintf(stderr, "Error: cHACApK_RRQR: malloc waa jpvt tau\n");
    goto error;
  }

  for (il=0; il<ndl; il++) {
    for (it=0; it<ndt; it++) {
      ill=il+nstrtl; itt=it+nstrtt;
      waa[il+lda*it]=cHACApK_entry_ij(lod[ill],lod[itt],i_bemv);
    }
  }

  lwork=-1;
  dgeqp3_(&ndl,&ndt,waa,&lda,jpvt,tau,work1,&lwork,&info);
  lwork=work1[0];
  work = (double *) malloc(lwork*sizeof(double));
  if(work==NULL) {
    fprintf(stderr, "Error: cHACApK_RRQR: malloc work\n");
    goto error;
  }
  dgeqp3_(&ndl,&ndt,waa,&lda,jpvt,tau,work,&lwork,&info);

  for (il=1; il<nn; il++) {
    zzz=fabs(waa[il+lda*il]/waa[0]);
    if(zzz<eps) break;
  }

  kRRQR=min(il,nn);
  if(kRRQR<kmin) {
    kRRQR=kmin;
  } else if(kRRQR>kmax) {
    kRRQR=kmax;
  }

  for (it=0; it<kRRQR; it++) {
    for (il=0; il<it; il++) {
      zab[(jpvt[il]-1)+ndt*it]=0.0;
    }
    for (il=it; il<ndt; il++) {
      zab[(jpvt[il]-1)+ndt*it]=waa[it+lda*il];
    }
  }

  // dorgqr_(&ndl,&nn,&nn,waa,&lda,tau,work,&lwork,&info);
  // dorgqr_(&ndl,&nn,&kRRQR,waa,&lda,tau,work,&lwork,&info);
  dorgqr_(&ndl,&kRRQR,&kRRQR,waa,&lda,tau,work,&lwork,&info);
  for (it=0; it<kRRQR; it++) {
    for (il=0; il<ndl; il++) {
      zaa[il+ndl*it]=waa[il+lda*it];
    }
  }

  free(work); free(waa); free(jpvt); free(tau);
  return kRRQR;
error:
  free(work); free(waa); free(jpvt); free(tau);
  return HACAPK_BUILD_ALLOCATION;
}


//***cHACApK_SVD
int cHACApK_SVD(
  double *zaa, // zaa(ndl,kmax)
  double *zab, // zab(ndt,kmax)
  double *param,
  int ndl,
  int ndt,
  int nstrtl,
  int nstrtt,
  int *lod,
  int i_bemv,
  int kmax,
  double eps,
  double znrmmat,
  double pSVD_EPS)
{
  double *prow,*pcol;
  int *lrow_msk,*lcol_msk;
  double *w,*work;
  double *u,*vt,*waa;
  int kmin,krank,kSVD,k,lstop_aca,nn,lwork,lda,ldu,ldvt,il,it,ill,itt,info;
  double znrm,zzz;
  char jobu,jobvt;

  kmin=param[64];
  // printf("nstrtl=%12d nstrtt=%12d ndl=%12d ndt=%12d kmax=%12d\n",nstrtl,nstrtt,ndl,ndt,kmax);
  krank=min(ndl,ndt);
  znrm=znrmmat*sqrt((double)ndl*(double)ndt);
  // allocate(lrow_msk(ndl),lcol_msk(ndt)); lrow_msk(:)=0; lcol_msk(:)=0; nrow_done=0; ncol_done=0
  kSVD=0; k=1; lstop_aca=0;

  nn=min(ndl,ndt);
  //print*,'nn=',nn,' eps=',eps
  lwork=10*nn; lda=ndl; ldu=ndl; ldvt=ndt;
  //allocate(w(nn),work(lwork),u(ldu,nn),vt(ldvt,nn),waa(ndl,ndt),waa2(ndl,ndt))
  w = (double *) calloc(nn,sizeof(double));
  work = (double *) calloc(lwork,sizeof(double));
  u = (double *) calloc(ldu*nn,sizeof(double));
  vt = (double *) calloc(nn*ldvt,sizeof(double));
  waa = (double *) calloc(ndl*ndt,sizeof(double));
  if(w==NULL || work==NULL || u==NULL || vt==NULL || waa==NULL) {
    fprintf(stderr, "Error: cHACApK_SVD: malloc w work u vt waa\n");
    goto error;
  }

  for (il=0; il<ndl; il++) {
    for (it=0; it<ndt; it++) {
      ill=il+nstrtl; itt=it+nstrtt;
      waa[il+ndl*it]=cHACApK_entry_ij(lod[ill],lod[itt],i_bemv);
    }
  }

  // HACApK_SVD=kmax; zaa=waa; zab=0.0d0; do il=1,nn; zab(il,il)=1.0d0; enddo; return
  //   waa2=waa

  //call dgesvd ( 'A', 'A', ndl, ndt, waa, lda, w, u, ldu, vt, ldvt, work, lwork, info)
  //call dgesvd ( 'S', 'S', ndl, ndt, waa, lda, w, u, ldu, vt, ldvt, work, lwork, info)
  jobu = 'S'; jobvt = 'S';
  RADIA_LAPACK_GESVD(&jobu, &jobvt, &ndl, &ndt, waa, &lda, w, u, &ldu, vt, &nn, work, &lwork, &info);
  // call HACApK_gesvd (waa,w,u,vt)

  //    print*, 'info_dgesvd=',info
  //    print*, 'eigenvalues_large=',w(1:10)
  //    print*, 'eigenvalues_small=',w(nn-10:nn)
  for (il=1; il<nn; il++) {
    zzz=w[il]/w[0];
    if(zzz<eps) {
      //!        print*,'HACApK_SVD; rank_e4=',il-1,'/',nn
      //        print*,'eigen_max=',w(1)
      //        print*,'eigen_il=',w(il)
      break;
    }
  }
  //!    if(il==nn+1) then
  //!      print*,'HACApK_SVD; rank_e4=',nn,'/',nn
  //!    endif

  kSVD=min(il,nn);
  if(kSVD<kmin) {
    kSVD=kmin;
    //   print*,'HACApK_SVD; rank_e4 is changed to',kmin
  } else if(kSVD>kmax) {
    kSVD=kmax;
    //   print*,'HACApK_SVD; rank_e4 is changed to',kmax
  }

  //za2=0.0; za1=0.0;
  for (it=0; it<kSVD; it++) {
    for (il=0; il<ndl; il++) {
      zaa[il+ndl*it]=u[il+it*ndl]*w[it];
    }
    for (il=0; il<ndt; il++) {
      zab[il+ndt*it]=vt[it+il*nn];
    }
  }

  free(w); free(work); free(u); free(vt); free(waa);
  return kSVD;
error:
  free(w); free(work); free(u); free(vt); free(waa);
  return HACAPK_BUILD_ALLOCATION;
}

#include "cHACApK_aca.inc"

/* Context and callback for parallel leaf fill via TaskManager */
typedef struct {
  st_cHACApK_leafmtx *st_lf;
  int kparam;
  double eps, ACA_EPS, znrmmat;
  double *param;
  int *lodl, *lodt;
  int i_bemv;
} fill_leaf_ctx;

/* Fill one leaf exactly.  ACA's rank cap is a storage/performance guard, not
 * a convergence criterion: accepting a block that merely hit kparam can
 * violate the requested eps by O(1), and a symmetric matvec cannot repair
 * that loss.  Saturated ACA leaves are therefore promoted to this dense path
 * instead of silently retaining an unconverged factorization. */
static int fill_dense_leaf_exact(
  st_cHACApK_leafmtx leaf, int *lodl, int *lodt, int i_bemv)
{
  const int ndl = leaf->ndl;
  const int ndt = leaf->ndt;
  const int nstrtl = leaf->nstrtl;
  const int nstrtt = leaf->nstrtt;
  leaf->ltmtx = 2;
  leaf->kt = 0;
  leaf->a2 = NULL;
#ifdef RAD_HACAPK_DENSE_LEAF_SINK
  if(cHACApK_dense_leaf_sink(leaf,lodl,lodt,i_bemv)) {
    leaf->a1 = NULL;
    return 1;
  }
#endif
  leaf->a1 = (double *) calloc((size_t)ndt*(size_t)ndl, sizeof(double));
  if(leaf->a1 == NULL) {
    fprintf(stderr, "sub cHACApK_fill_leafmtx_hyp; dense a1 allocation failed !\n");
    fprintf(stderr, "ndt=%d ndl=%d\n",ndt,ndl);
    return 0;
  }
#ifdef RAD_HACAPK_BATCH_ENTRIES
  /* Preserve row-major dense storage and exact entries while amortizing the
   * CUDA callback transfer/synchronization across contiguous leaf entries. */
  {
    int rows[RAD_HACAPK_BATCH_SIZE], columns[RAD_HACAPK_BATCH_SIZE];
    const size_t total=(size_t)ndl*(size_t)ndt;
    for(size_t start=0;start<total;start+=RAD_HACAPK_BATCH_SIZE) {
      const int count=(int)((total-start)<RAD_HACAPK_BATCH_SIZE ? total-start : RAD_HACAPK_BATCH_SIZE);
      for(int k=0;k<count;++k) {
        const size_t index=start+(size_t)k;
        rows[k]=lodl[nstrtl+(int)(index/(size_t)ndt)];
        columns[k]=lodt[nstrtt+(int)(index%(size_t)ndt)];
      }
      cHACApK_entry_batch(count,rows,columns,i_bemv,leaf->a1+start);
    }
  }
#else
  if (cHACApK_index_set_entries) {
    cHACApK_index_set_entries(ndl,ndt,lodl+nstrtl,lodt+nstrtt,leaf->a1,
                             cHACApK_index_set_context);
    return 1;
  }
  for (int il=0; il<ndl; il++) {
    const int ill=il+nstrtl;
    for (int it=0; it<ndt; it++) {
      const int itt=it+nstrtt;
      leaf->a1[it+ndt*il]=cHACApK_entry_ij(
        lodl[ill],lodt[itt],i_bemv);
    }
  }
#endif
  return 1;
}

static void fill_one_leaf_block(int idx, void *data) {
  fill_leaf_ctx *ctx = (fill_leaf_ctx*)data;
  int ip = idx + 1;  /* 0-based idx to 1-based ip */
  st_cHACApK_leafmtx *st_lf = ctx->st_lf;
  int kparam = ctx->kparam;
  double eps = ctx->eps;
  double ACA_EPS = ctx->ACA_EPS;
  double znrmmat = ctx->znrmmat;
  double *param = ctx->param;
  int *lodl = ctx->lodl;
  int *lodt = ctx->lodt;
  int i_bemv = ctx->i_bemv;

  int ndl   = st_lf[ip]->ndl;
  int ndt   = st_lf[ip]->ndt;
  int nstrtl= st_lf[ip]->nstrtl;
  int nstrtt= st_lf[ip]->nstrtt;
  int ltmtx = st_lf[ip]->ltmtx;

  /* Symmetric fill: strictly-lower leaves stay EMPTY (a1=a2=NULL, kt=0) -- matvec_sym skips
   * nstrtl > nstrtt and mirrors the upper leaf, so their fill would never be read. */
  if (g_sym_fill && nstrtl > nstrtt) { st_lf[ip]->kt = 0; return; }

  if(ltmtx==1) {
    /* Low-rank block: use ACA+ */
    double *zab = (double *) calloc(ndt*kparam, sizeof(double));
    double *zaa = (double *) calloc(ndl*kparam, sizeof(double));
    if(zab == NULL || zaa == NULL) {
      fprintf(stderr, "sub cHACApK_fill_leafmtx_hyp; zab,zaa Memory allocation failed !\n");
      fprintf(stderr, "ip=%d ndt=%d ndl=%d kparam=%d\n",ip,ndt,ndl,kparam);
      st_lf[ip]->kt = HACAPK_BUILD_ALLOCATION;
      if(zab) free(zab);
      if(zaa) free(zaa);
      return;
    }

    int kt = -1;
    if(cHACApK_lowrank_block) kt=cHACApK_lowrank_block(ndl,ndt,lodl+nstrtl,lodt+nstrtt,eps,kparam,zaa,zab,cHACApK_lowrank_context);
    if(kt>=0) {
    } else if(param[60]==1) {
      kt=cHACApK_aca(zaa,zab,param,ndl,ndt,nstrtl,nstrtt,lodl,i_bemv,kparam,eps,znrmmat,ACA_EPS);
    } else if(param[60]==2) {
      kt=cHACApK_acaplus(zaa,zab,param,ndl,ndt,nstrtl,nstrtt,lodl,i_bemv,kparam,eps,znrmmat,ACA_EPS);
    } else if(param[60]==3) {
      kt=cHACApK_SVD(zaa,zab,param,ndl,ndt,nstrtl,nstrtt,lodl,i_bemv,kparam,eps,znrmmat,ACA_EPS);
    } else if(param[60]==5) {
      kt=cHACApK_RRQR(zaa,zab,param,ndl,ndt,nstrtl,nstrtt,lodl,i_bemv,kparam,eps,znrmmat,ACA_EPS);
    } else {
      kt = HACAPK_BUILD_METHOD;
    }
    if (kt < 0) {
      st_lf[ip]->kt = kt;
      free(zab); free(zaa);
      return;
    }

    /* Reaching kparam while both block dimensions are larger means ACA
     * exhausted the rank budget; it does NOT mean the eps criterion passed.
     * Dense promotion is the correctness-preserving fallback. */
    if(kt >= kparam && kparam < ndl && kparam < ndt) {
      free(zab); free(zaa);
      if (!fill_dense_leaf_exact(st_lf[ip],lodl,lodt,i_bemv))
        st_lf[ip]->kt = HACAPK_BUILD_ALLOCATION;
      return;
    }

    st_lf[ip]->kt=kt;
    if (kt == 0) {
      free(zab); free(zaa);
      return;
    }
    st_lf[ip]->a1 = (double *) calloc(ndt*kt,sizeof(double));
    st_lf[ip]->a2 = (double *) calloc(ndl*kt,sizeof(double));
    if(st_lf[ip]->a1 == NULL || st_lf[ip]->a2 == NULL) {
      fprintf(stderr, "sub cHACApK_fill_leafmtx_hyp; a1,a2 Memory allocation failed !\n");
      fprintf(stderr, "ip=%d ndt=%d ndl=%d kt=%d\n",ip,ndt,ndl,kt);
      st_lf[ip]->kt = HACAPK_BUILD_ALLOCATION;
      free(zab); free(zaa);
      return;
    }
    for (int il=0; il<ndt*kt; il++) st_lf[ip]->a1[il]=zab[il];
    for (int il=0; il<ndl*kt; il++) st_lf[ip]->a2[il]=zaa[il];
    free(zab); free(zaa);

  } else if(ltmtx==2) {
    if (!fill_dense_leaf_exact(st_lf[ip],lodl,lodt,i_bemv))
      st_lf[ip]->kt = HACAPK_BUILD_ALLOCATION;
  }
}

//***cHACApK_fill_leafmtx_hyp
// TaskManager parallelization over leaf blocks (replaces OpenMP dynamic scheduling)
int cHACApK_fill_leafmtx_hyp(
  st_cHACApK_leafmtx *st_lf,
  int i_bemv,
  double *param,
  double znrmmat,
  int *lpmd,
  int *lnmtx,
  int *lodl, // [nd]
  int *lodt, // [nd]
  int nd,
  int nlf)
{
  int mpinr,mpilog,nrank,icomm,kparam;
  int ip;
  double eps,ACA_EPS;

  mpinr=lpmd[3]; mpilog=lpmd[4]; nrank=lpmd[2]; icomm=lpmd[1];
  eps=param[71]; ACA_EPS=param[72]*eps; kparam=(int)param[63];

  /* Parallel leaf fill using TaskManager (via C wrapper)
   * Each leaf block is filled independently */
  {
    fill_leaf_ctx fctx;
    fctx.st_lf = st_lf;
    fctx.kparam = kparam;
    fctx.eps = eps;
    fctx.ACA_EPS = ACA_EPS;
    fctx.znrmmat = znrmmat;
    fctx.param = param;
    fctx.lodl = lodl;
    fctx.lodt = lodt;
    fctx.i_bemv = i_bemv;

    hacapk_parallel_for(nlf, fill_one_leaf_block, &fctx);
  }

  /* Each worker writes only its own leaf. Check results after the join. */
  for (int ip = 1; ip <= nlf; ++ip) {
    if (st_lf[ip]->kt < 0) return st_lf[ip]->kt;
  }
  return 0;
}

//***cHACApK_count_lntmx
void cHACApK_count_lntmx(
  st_cHACApK_cluster st_cltl,
  st_cHACApK_cluster st_cltt,
  double *param,
  int *lpmd,
  int *lnmtx,
  int nofc,
  int nffc,
  int *p_ndpth)
{
  int ndpth,ndl,ndt,nstrtl,nstrtt,nnsonl,nnsont,nleaf,nlmax,mdpth;
  double zs,zdistlt,zeta;
  int id,il,it;

  ndpth=*p_ndpth;

  ndl=st_cltl->nsize*nffc; ndt=st_cltt->nsize*nffc;
  /* Convert element-based cluster start indices to DOF-based indices */
  nstrtl=(st_cltl->nstrt-1)*nffc+1; nstrtt=(st_cltt->nstrt-1)*nffc+1;
  nnsonl=st_cltl->nnson; nnsont=st_cltt->nnson;
  /* Convert element-based leaf_size to DOF-based threshold */
  nleaf=((int)param[21]+1)*nffc; nlmax=(int)(param[22]*nofc)*nffc;

  // printf("ndl=%12d; nleaf=%12d",ndl,nleaf); stop

  ndpth=ndpth+1;
  mdpth=param[53];

  zs=0.0;
  for(id=1; id<=st_cltl->ndim; id++) {
    if(st_cltl->bmax[id]<st_cltt->bmin[id]) {
      zs=zs+(st_cltt->bmin[id]-st_cltl->bmax[id])*(st_cltt->bmin[id]-st_cltl->bmax[id]);
    } else if(st_cltt->bmax[id]<st_cltl->bmin[id]) {
      zs=zs+(st_cltl->bmin[id]-st_cltt->bmax[id])*(st_cltl->bmin[id]-st_cltt->bmax[id]);
    } else {
    }
  }
  zdistlt=sqrt(zs);
  zeta=param[51];

 /* A symmetric H-matrix mirrors only strictly upper leaves.  A diagonal
  * leaf is applied exactly once, so ACA there would be neither symmetric nor
  * positive-semidefinite even when the entry kernel is.  Keep every diagonal
  * cluster dense for that mode; off-diagonal leaves remain compressible. */
 if((!g_sym_fill || nstrtl != nstrtt)
    && (st_cltl->zwdth<=zeta*zdistlt || st_cltt->zwdth<=zeta*zdistlt)
    && (ndl>=nleaf && ndt>=nleaf && ndl<=nlmax && ndt<=nlmax)
   ) {
    if(param[52]==0
       || param[52]==1 &&((nstrtl+ndl)!=nstrtt && (nstrtt+ndt)!=nstrtl)) {
      lnmtx[1]=lnmtx[1]+1;
      *p_ndpth=ndpth;
      return;
    }
 }
 if(ndpth==mdpth || (nnsonl==0 || nnsont==0 || ndl<=nleaf || ndt<=nleaf)) {
   lnmtx[2]=lnmtx[2]+1;
   *p_ndpth=ndpth;
   return;
 }
 lnmtx[3]=lnmtx[3]+1;
 for(il=1; il<=nnsonl; il++) {
   for(it=1; it<=nnsont; it++) {
     cHACApK_count_lntmx(st_cltl->pc_sons[il],st_cltt->pc_sons[it],param,lpmd,lnmtx,nofc,nffc,&ndpth);
     ndpth=ndpth-1;
   }
 }
 *p_ndpth=ndpth;
}

//***cHACApK_generate_leafmtx
void cHACApK_generate_leafmtx(
  st_cHACApK_leafmtx *st_leafmtx,
  st_cHACApK_cluster st_cltl,
  st_cHACApK_cluster st_cltt,
  double *param,
  int *lpmd,
  int *lnmtx,
  int nofc,
  int nffc,
  int *p_nlf,
  int *p_ndpth)
{
  int nlf,ndpth,ndl,ndt,nstrtl,nstrtt,nnsonl,nnsont,nleaf,nlmax,mdpth;
  double zs,zdistlt,zeta;
  int id,il,it;

  nlf=*p_nlf;
  ndpth=*p_ndpth;

  ndl=st_cltl->nsize*nffc; ndt=st_cltt->nsize*nffc;
  /* Convert element-based cluster start indices to DOF-based indices */
  nstrtl=(st_cltl->nstrt-1)*nffc+1; nstrtt=(st_cltt->nstrt-1)*nffc+1;
  nnsonl=st_cltl->nnson; nnsont=st_cltt->nnson;
  // printf("%12d %12d %12d %12d\n",nnsonl,ndl,nnsont,ndt);
  /* Convert element-based leaf_size to DOF-based threshold */
  nleaf=((int)param[21]+1)*nffc; nlmax=(int)(param[22]*nofc)*nffc;
  // printf("nlmax=%12d\n",nlmax); stop

  ndpth=ndpth+1;
  mdpth=param[53];

  zs=0.0;
  for(id=1; id<=st_cltl->ndim; id++) {
    if(st_cltl->bmax[id]<st_cltt->bmin[id]) {
      zs=zs+(st_cltt->bmin[id]-st_cltl->bmax[id])*(st_cltt->bmin[id]-st_cltl->bmax[id]);
    } else if(st_cltt->bmax[id]<st_cltl->bmin[id]) {
      zs=zs+(st_cltl->bmin[id]-st_cltt->bmax[id])*(st_cltl->bmin[id]-st_cltt->bmax[id]);
    } else {
    }
  }
  // zdistlt=max(sqrt(zs)-st_cltl->zwdth/ndl-st_cltt->zwdth/ndt,0.0);
  zdistlt=sqrt(zs);
  zeta=param[51];

 /* Must exactly mirror cHACApK_count_lntmx above so allocation and fill see
  * the same symmetric-diagonal topology. */
 if((!g_sym_fill || nstrtl != nstrtt)
    && (st_cltl->zwdth<=zeta*zdistlt || st_cltt->zwdth<=zeta*zdistlt)
    && (ndl>=nleaf && ndt>=nleaf && ndl<=nlmax && ndt<=nlmax)
   ) {
    if(param[52]==0
       || param[52]==1 &&((nstrtl+ndl)!=nstrtt && (nstrtt+ndt)!=nstrtl)) {
      nlf=nlf+1;
      st_leafmtx[nlf]->nstrtl=nstrtl; st_leafmtx[nlf]->ndl=ndl;
      st_leafmtx[nlf]->nstrtt=nstrtt; st_leafmtx[nlf]->ndt=ndt;
      st_leafmtx[nlf]->kt=0;
      st_leafmtx[nlf]->ltmtx=1;
      *p_nlf=nlf;
      *p_ndpth=ndpth;
      return;
    }
 }
 // if(ndpth==mdpth || (nnsonl==0 || nnsont==0 || (ndl<=nleaf && ndt<=nleaf))) {
 if(ndpth==mdpth || (nnsonl==0 || nnsont==0 || ndl<=nleaf || ndt<=nleaf)) {
 // if((nnsonl==0 || nnsont==0 || ndl<=nleaf || ndt<=nleaf)) {
   nlf=nlf+1;
   st_leafmtx[nlf]->nstrtl=nstrtl; st_leafmtx[nlf]->ndl=ndl;
   st_leafmtx[nlf]->nstrtt=nstrtt; st_leafmtx[nlf]->ndt=ndt;
   st_leafmtx[nlf]->ltmtx=2;
   // st_leafmtx[nlf]->a1 = (double *) malloc(sizeof(double)*(ndt*ndl));
   *p_nlf=nlf;
   *p_ndpth=ndpth;
   return;
 }
 for(il=1; il<=nnsonl; il++) {
   for(it=1; it<=nnsont; it++) {
     cHACApK_generate_leafmtx(st_leafmtx,st_cltl->pc_sons[il],st_cltt->pc_sons[it],param,lpmd,lnmtx,nofc,nffc,&nlf,&ndpth);
     ndpth=ndpth-1;
   }
 }
 *p_nlf=nlf;
 *p_ndpth=ndpth;
}

//***cHACApK_sort_leafmtx
void cHACApK_sort_leafmtx(
  st_cHACApK_leafmtx *st_leafmtx,
  int nlf)
{
  int ilp,ips,ip,il;
  cHACApK_qsort_row_leafmtx(st_leafmtx,1,nlf);
  ilp=1; ips=1;
  for(ip=1; ip<=nlf; ip++) {
    il=st_leafmtx[ip]->nstrtl;
    if(il<ilp) {    printf("Error!; HACApK_sort_leafmtx row_sort\n");
    } else if(il>ilp) {
      cHACApK_qsort_col_leafmtx(st_leafmtx,ips,ip-1);
      ilp=il; ips=ip;
    }
  }
  cHACApK_qsort_col_leafmtx(st_leafmtx,ips,nlf);
}

//***cHACApK_qsort_col_leafmtx
void cHACApK_qsort_col_leafmtx(
  st_cHACApK_leafmtx *st_leafmtx,
  int nlf_s,
  int nlf_e)
{
  st_cHACApK_leafmtx st_www;
  int nl,nr,nlr2,nlt,nrt,nlrt,nmid;

  if(nlf_s>=nlf_e) return;
  nl = nlf_s; nr = nlf_e; nlr2=nl+(nr-nl)/2;
  nlt=st_leafmtx[nl]->nstrtt; nrt=st_leafmtx[nr]->nstrtt; nlrt=st_leafmtx[nlr2]->nstrtt;
  nmid=cHACApK_med3(nlt,nrt,nlrt);
  // printf("nlf_s=%12d nlf_e=%12d nlr2=%12d nmid=%12d\n",nlf_s,nlf_e,nlr2,nmid);
  for(;;) {
    while(st_leafmtx[nl]->nstrtt < nmid) { nl=nl+1; }
    while(st_leafmtx[nr]->nstrtt > nmid) { nr=nr-1; }
    if(nl >= nr) break;
    st_www = st_leafmtx[nl]; st_leafmtx[nl] = st_leafmtx[nr]; st_leafmtx[nr] = st_www;
    nl=nl+1; nr=nr-1;
  }
  cHACApK_qsort_col_leafmtx(st_leafmtx,nlf_s,nl-1);
  cHACApK_qsort_col_leafmtx(st_leafmtx,nr+1 ,nlf_e);
}

//***cHACApK_qsort_row_leafmtx
void cHACApK_qsort_row_leafmtx(
  st_cHACApK_leafmtx *st_leafmtx,
  int nlf_s,
  int nlf_e)
{
  st_cHACApK_leafmtx st_www;
  int nl,nr,nlr2,nmid;

  if(nlf_s>=nlf_e) return;
  nl = nlf_s; nr = nlf_e; nlr2=nl+(nr-nl)/2;
  nmid=cHACApK_med3(st_leafmtx[nl]->nstrtl,st_leafmtx[nr]->nstrtl,st_leafmtx[nlr2]->nstrtl);
  // nmid=st_leafmtx[nlr]->nstrtl;
  // printf("nlf_s=%12d nlf_e=%12d nlr2=%12d nmid=%12d\n",nlf_s,nlf_e,nlr2,nmid);
  for(;;) {
    while(st_leafmtx[nl]->nstrtl < nmid) { nl=nl+1; }
    while(st_leafmtx[nr]->nstrtl > nmid) { nr=nr-1; }
    if(nl >= nr) break;
    st_www = st_leafmtx[nl]; st_leafmtx[nl] = st_leafmtx[nr]; st_leafmtx[nr] = st_www;
    nl=nl+1; nr=nr-1;
  }
  cHACApK_qsort_row_leafmtx(st_leafmtx,nlf_s,nl-1);
  cHACApK_qsort_row_leafmtx(st_leafmtx,nr+1 ,nlf_e);
}

//***cHACApK_free_st_clt
void cHACApK_free_st_clt(
  st_cHACApK_cluster st_clt)
{
  int nnson,ic;
  if (!st_clt) return;
  nnson=st_clt->nnson;
  for(ic=1; ic<=nnson; ic++) {
    cHACApK_free_st_clt(st_clt->pc_sons[ic]);
  }
  free(st_clt->bmin);
  free(st_clt->bmax);
  free(st_clt->pc_sons);
  free(st_clt);
}

//***cHACApK_generate_cluster
st_cHACApK_cluster cHACApK_generate_cluster(
  int *p_nmbr,
  int ndpth,
  int nstrt,
  int nsize,
  int ndim,
  int nson)
{
  st_cHACApK_cluster st_clt;
  int nmbr;
  nmbr=*p_nmbr;

  st_clt = (st_cHACApK_cluster) calloc(1,sizeof(st_cHACApK_cluster_t));
  if(st_clt==NULL) {
    fprintf(stderr, "Error: cHACApK_generate_cluster: malloc st_clt\n");
    goto error;
  }
  st_clt->bmin = NULL;
  st_clt->bmax = NULL;

  nmbr=nmbr+1;
  st_clt->nstrt=nstrt; st_clt->nsize=nsize; st_clt->ndim=ndim; st_clt->nnson=nson;
  st_clt->nmbr=nmbr; st_clt->ndpth=ndpth;
  st_clt->pc_sons = (st_cHACApK_cluster *) calloc(nson+1, sizeof(st_cHACApK_cluster));
  if(st_clt->pc_sons==NULL) {
    fprintf(stderr, "Error: cHACApK_generate_cluster: malloc st_clt->pc_sons\n");
    goto error;
  }

  *p_nmbr=nmbr;
  return st_clt;
error:
  free(st_clt);
  return NULL;
}

//***cHACApK_bndbox
int cHACApK_bndbox(
  st_cHACApK_cluster st_clt,
  double **zgmid_t, // 2D array [st_clt->ndim+1][nofc+1]
  int *lod,
  int nofc)
{
  int ic,l,ndim,id,il;
  double zwdth;

  for(ic=1; ic<=st_clt->nnson; ic++) {
    if(ic==1) { l=1; }
    else { l=l+st_clt->pc_sons[ic-1]->nsize; }
    int status = cHACApK_bndbox(st_clt->pc_sons[ic],zgmid_t,&(lod[l-1]),nofc);
    if (status) return status;
  }
  ndim=st_clt->ndim;
  st_clt->bmin = (double *) malloc(sizeof(double)*(ndim+1));
  st_clt->bmax = (double *) malloc(sizeof(double)*(ndim+1));
  if(st_clt->bmin==NULL || st_clt->bmax==NULL) {
    fprintf(stderr, "Error: cHACApK_bndbox: malloc st_clt->bmin st_clt->bmax\n");
    goto error;
  }
  if(st_clt->nnson == 0) {
    /* leaf: box of the point SUPPORTS (centre +- radius when a radius table is set) */
    {
      if (g_element_bounds) {
        for (id=1; id<=ndim; ++id) {
          const double *box = g_element_bounds + 6*(lod[1]-1);
          st_clt->bmin[id] = box[id-1];
          st_clt->bmax[id] = box[id+2];
        }
        for (il=2; il<=st_clt->nsize; ++il) {
          const double *box = g_element_bounds + 6*(lod[il]-1);
          for (id=1; id<=ndim; ++id) {
            if (box[id-1] < st_clt->bmin[id]) st_clt->bmin[id] = box[id-1];
            if (box[id+2] > st_clt->bmax[id]) st_clt->bmax[id] = box[id+2];
          }
        }
      } else {
        const double r1 = g_point_radius ? g_point_radius[lod[1]-1] : 0.0;
        for(id=1; id<=ndim; id++) {
          st_clt->bmin[id]=zgmid_t[id][lod[1]]-r1; st_clt->bmax[id]=zgmid_t[id][lod[1]]+r1;
        }
        for(il=2; il<=st_clt->nsize; il++) {
          const double r = g_point_radius ? g_point_radius[lod[il]-1] : 0.0;
          for(id=1; id<=ndim; id++) {
            if(zgmid_t[id][lod[il]]-r < st_clt->bmin[id]) st_clt->bmin[id] = zgmid_t[id][lod[il]]-r;
            if(st_clt->bmax[id] < zgmid_t[id][lod[il]]+r) st_clt->bmax[id] = zgmid_t[id][lod[il]]+r;
          }
        }
      }
    }
  } else {
    for(id=1; id<=ndim; id++) {
      st_clt->bmin[id]=st_clt->pc_sons[1]->bmin[id];
      st_clt->bmax[id]=st_clt->pc_sons[1]->bmax[id];
    }
    for(il=2; il<=st_clt->nnson; il++) {
      for(id=1; id<=ndim; id++) {
        if(st_clt->pc_sons[il]->bmin[id] < st_clt->bmin[id]) st_clt->bmin[id]=st_clt->pc_sons[il]->bmin[id];
        if(st_clt->bmax[id] < st_clt->pc_sons[il]->bmax[id]) st_clt->bmax[id]=st_clt->pc_sons[il]->bmax[id];
      }
    }
  }
  zwdth=(st_clt->bmax[1]-st_clt->bmin[1])*(st_clt->bmax[1]-st_clt->bmin[1]);
  for(id=2; id<=ndim; id++) {
    zwdth=zwdth+(st_clt->bmax[id]-st_clt->bmin[id])*(st_clt->bmax[id]-st_clt->bmin[id]);
  }
  st_clt->zwdth=sqrt(zwdth);
  return 0;
error:
  return HACAPK_BUILD_ALLOCATION;
}

//***cHACApK_generate_cbitree
// ITERATIVE VERSION: Uses explicit stack instead of recursion
// to avoid stack overflow for large problems (>30,000 elements)
int cHACApK_generate_cbitree(
  st_cHACApK_cluster *p_st_clt,
  double **zgmid_t, // 2D array [ndim+1][md+1]
  double *param,
  int *lpmd,
  int *lod,
  int *p_ndpth,
  int ndscd,
  int nsrt,
  int nd,
  int md,
  int ndim,
  int *p_nclst)
{
  // Stack frame structure for iterative traversal
  typedef struct {
    st_cHACApK_cluster *p_result;  // Where to store the cluster
    int *lod_ptr;                   // Pointer into lod array
    int nsrt;                       // Start index
    int nd;                         // Number of elements
    int ndpth;                      // Current depth
    int phase;                      // 0=process, 1=after left, 2=after right
    st_cHACApK_cluster parent_clt;  // Parent cluster for storing result
    int nl;                         // Split position (saved for phase 1->2)
  } StackFrame;

  int minsz = param[21];
  int nclst = *p_nclst;
  int ndpth_init = *p_ndpth;

  // Estimate max depth: log2(nd/minsz) + safety margin
  int max_depth = 64;  // Should be enough for billions of elements

  *p_st_clt = NULL;
  int status = HACAPK_BUILD_ALLOCATION;
  // Allocate stack
  StackFrame *stack = (StackFrame*)malloc(sizeof(StackFrame) * max_depth);
  if (!stack) {
    fprintf(stderr, "Error: cHACApK_generate_cbitree: malloc stack failed\n");
    return status;
  }

  // Allocate reusable min/max arrays (avoid malloc per call)
  double *zlmin = (double*)malloc(sizeof(double) * (ndim + 1));
  double *zlmax = (double*)malloc(sizeof(double) * (ndim + 1));
  if (!zlmin || !zlmax) {
    fprintf(stderr, "Error: cHACApK_generate_cbitree: malloc zlmin/zlmax failed\n");
    goto cleanup;
  }

  // Initialize stack with root node
  int sp = 0;
  stack[sp].p_result = p_st_clt;
  stack[sp].lod_ptr = lod;
  stack[sp].nsrt = nsrt;
  stack[sp].nd = nd;
  stack[sp].ndpth = ndpth_init;
  stack[sp].phase = 0;
  stack[sp].parent_clt = NULL;
  stack[sp].nl = 0;
  sp++;

  while (sp > 0) {
    sp--;
    StackFrame *f = &stack[sp];

    if (f->phase == 0) {
      // Phase 0: Process this node
      int cur_ndpth = f->ndpth + 1;
      int cur_nd = f->nd;
      int cur_nsrt = f->nsrt;
      int *cur_lod = f->lod_ptr;

      if (cur_nd <= minsz) {
        // Leaf node
        st_cHACApK_cluster st_clt = cHACApK_generate_cluster(&nclst, cur_ndpth, cur_nsrt, cur_nd, ndim, 0);
        if (!st_clt) goto cleanup;
        st_clt->ndscd = cur_nd;
        *(f->p_result) = st_clt;
        // Done with this node, continue to next
      } else {
        // Internal node: need to split
        // Find bounding box
        int id, il;
        for (id = 1; id <= ndim; id++) {
          zlmin[id] = zgmid_t[id][cur_lod[1]];
          zlmax[id] = zlmin[id];
          for (il = 2; il <= cur_nd; il++) {
            double zg = zgmid_t[id][cur_lod[il]];
            if (zg < zlmin[id]) zlmin[id] = zg;
            else if (zlmax[id] < zg) zlmax[id] = zg;
          }
        }

        // Find split dimension (largest extent) -- needed for the BBOX path AND
        // as fallback if PCA fails (collinear points / dsyev info != 0).
        double zdiff = zlmax[1] - zlmin[1];
        int ncut = 1;
        for (id = 1; id <= ndim; id++) {
          double zidiff = zlmax[id] - zlmin[id];
          if (zidiff > zdiff) {
            zdiff = zidiff;
            ncut = id;
          }
        }
        double zlmid = (zlmax[ncut] + zlmin[ncut]) / 2.0;

        // Strategy dispatch: PCA split (better on flat / elongated geometries)
        // or BBOX midpoint split (historical default, all existing tests rely on it).
        int nl = -1;  /* will hold the 1-based "first right-side" pointer */
        if (cHACApK_get_cluster_strategy() == CHACAPK_CLUSTER_PCA) {
          int n_left = cHACApK_pca_split(zgmid_t, cur_lod, cur_nd, ndim);
          if (n_left > 0) {
            nl = n_left + 1;  /* 1-based first right-side index */
          }
          /* n_left == -1 (covariance singular, dsyev fail, or degenerate split)
           * -> fall through to BBOX path below */
        }
        if (nl < 0) {
          // BBOX midpoint partition (default / fallback)
          int nl_bb = 1, nr = cur_nd;
          while (nl_bb < nr) {
            while (nl_bb < cur_nd && zgmid_t[ncut][cur_lod[nl_bb]] <= zlmid) nl_bb++;
            while (nr >= 0 && zgmid_t[ncut][cur_lod[nr]] > zlmid) nr--;
            if (nl_bb < nr) {
              int nh = cur_lod[nl_bb];
              cur_lod[nl_bb] = cur_lod[nr];
              cur_lod[nr] = nh;
            }
          }
          nl = nl_bb;
        }

        // Create parent cluster
        st_cHACApK_cluster st_clt = cHACApK_generate_cluster(&nclst, cur_ndpth, cur_nsrt, cur_nd, ndim, 2);
        if (!st_clt) goto cleanup;
        st_clt->ndscd = cur_nd;
        *(f->p_result) = st_clt;

        // Save state for returning after children
        f->phase = 1;
        f->parent_clt = st_clt;
        f->nl = nl;
        f->ndpth = cur_ndpth;
        sp++;  // Push this frame back

        // Check stack overflow
        if (sp >= max_depth - 2) {
          fprintf(stderr, "Error: cHACApK_generate_cbitree: stack overflow (depth=%d)\n", sp);
          status = HACAPK_BUILD_TREE_DEPTH;
          goto cleanup;
        }

        // Push left child
        stack[sp].p_result = &(st_clt->pc_sons[1]);
        stack[sp].lod_ptr = cur_lod;
        stack[sp].nsrt = cur_nsrt;
        stack[sp].nd = nl - 1;
        stack[sp].ndpth = cur_ndpth;
        stack[sp].phase = 0;
        stack[sp].parent_clt = NULL;
        stack[sp].nl = 0;
        sp++;
      }
    } else if (f->phase == 1) {
      // Phase 1: After left child, now push right child
      f->phase = 2;
      sp++;  // Push this frame back

      st_cHACApK_cluster parent = f->parent_clt;
      int nl = f->nl;
      int cur_ndpth = f->ndpth;
      int cur_nd = f->nd;
      int cur_nsrt = f->nsrt;
      int *cur_lod = f->lod_ptr;

      // Push right child
      stack[sp].p_result = &(parent->pc_sons[2]);
      stack[sp].lod_ptr = &(cur_lod[nl - 1]);
      stack[sp].nsrt = cur_nsrt + nl - 1;
      stack[sp].nd = cur_nd - nl + 1;
      stack[sp].ndpth = cur_ndpth;
      stack[sp].phase = 0;
      stack[sp].parent_clt = NULL;
      stack[sp].nl = 0;
      sp++;
    }
    // Phase 2: After right child, just continue (parent already set)
  }

  status = 0;
cleanup:
  free(zlmin);
  free(zlmax);
  free(stack);

  if (status) {
    cHACApK_free_st_clt(*p_st_clt);
    *p_st_clt = NULL;
    return status;
  }
  *p_nclst = nclst;
  *p_ndpth = ndpth_init;  // Restore original depth (caller expects this)
  return 0;
}
