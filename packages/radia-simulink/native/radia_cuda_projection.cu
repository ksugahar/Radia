#include "mex.h"
extern "C" void RadiaProjectionGateway(int,mxArray**,int,const mxArray**);
#ifdef RADIA_MEX_SHARED_GATEWAY
#define RADIA_PROJECTION_ENTRY dispatchCudaProjection
#else
#define RADIA_PROJECTION_ENTRY mexFunction
#endif
void RADIA_PROJECTION_ENTRY(int outputs, mxArray** out, int inputs, const mxArray** in)
{
    RadiaProjectionGateway(outputs, out, inputs, in);
}
