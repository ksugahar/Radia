#ifndef RAD_CLASSIC_BLOCK_INCLUDED
#define RAD_CLASSIC_BLOCK_INCLUDED
#include <cmath>
#include "rad_classic_field_kernel.h"
#define RAD_CLASSIC_BLOCK_BODY
#include "rad_classic_current_block_kernel.h"
#if defined(__CUDACC__)
#define RAD_CLASSIC_DEVICE_FLOAT
#include "rad_classic_current_block_kernel.h"
#undef RAD_CLASSIC_DEVICE_FLOAT
#endif
#undef RAD_CLASSIC_BLOCK_BODY
#elif defined(RAD_CLASSIC_BLOCK_BODY)
#if defined(RAD_CLASSIC_DEVICE_FLOAT)
#define RAD_CLASSIC_NAMESPACE rad_classic_field_float
#define RAD_CLASSIC_REAL float
#define RAD_CLASSIC_BLOCK_HD __device__
#elif defined(__CUDACC__)
#define RAD_CLASSIC_NAMESPACE rad_classic_field
#define RAD_CLASSIC_REAL double
#define RAD_CLASSIC_BLOCK_HD __host__ __device__
#else
#define RAD_CLASSIC_NAMESPACE rad_classic_field
#define RAD_CLASSIC_REAL double
#define RAD_CLASSIC_BLOCK_HD
#endif
#define RAD_CLASSIC_VALUE(value) static_cast<RAD_CLASSIC_REAL>(value)

namespace RAD_CLASSIC_NAMESPACE {

#if defined(RAD_CLASSIC_DEVICE_FLOAT)
using std::sqrt;
using std::log;
#endif

struct LengthRepair {
    RAD_CLASSIC_REAL absolute, relative, zero;
    bool enabled;

    RAD_CLASSIC_BLOCK_HD RAD_CLASSIC_REAL Magnitude(RAD_CLASSIC_REAL value) const
    {
        if(!enabled) return RAD_CLASSIC_VALUE(0.);
        const RAD_CLASSIC_REAL from_relative = relative * value;
        const RAD_CLASSIC_REAL maximum = from_relative < absolute ? absolute : from_relative;
        return value != RAD_CLASSIC_VALUE(0.) ? maximum : (maximum < zero ? zero : maximum);
    }
};

struct BlockCorners { RAD_CLASSIC_REAL x0,x1,y0,y1,z0,z1; };

RAD_CLASSIC_BLOCK_HD inline BlockCorners CurrentBlockCorners(
    Vec3 point, Vec3 center, Vec3 dimensions, LengthRepair repair)
{
    Vec3 P_min_CenPo = {point.x-center.x, point.y-center.y, point.z-center.z};

    const RAD_CLASSIC_REAL dConst1 = RAD_CLASSIC_VALUE(0.5);
    Vec3 HalfDim = {dConst1*dimensions.x, dConst1*dimensions.y, dConst1*dimensions.z};

    struct { RAD_CLASSIC_REAL x[2],y[2],z[2];} BfSt;
    for(int ii=0; ii<=1; ii++)
    {
        int Eps=ii*2-1;
        BfSt.x[ii] = -P_min_CenPo.x+Eps*HalfDim.x;
        BfSt.y[ii] = -P_min_CenPo.y+Eps*HalfDim.y;
        BfSt.z[ii] = -P_min_CenPo.z+Eps*HalfDim.z;

// Artificial shift of an observation point a bit right of the block's border
// if the point is exactly on the boarder (to avoid "divide by zero" error):
        if(BfSt.x[ii]==RAD_CLASSIC_VALUE(0.)) BfSt.x[ii] = repair.Magnitude(HalfDim.x);
        if(BfSt.y[ii]==RAD_CLASSIC_VALUE(0.)) BfSt.y[ii] = repair.Magnitude(HalfDim.y);
        if(BfSt.z[ii]==RAD_CLASSIC_VALUE(0.)) BfSt.z[ii] = repair.Magnitude(HalfDim.z);
    }

    return {BfSt.x[0], BfSt.x[1], BfSt.y[0], BfSt.y[1], BfSt.z[0], BfSt.z[1]};
}

struct BlockMoments {
    Vec3 integral;
    RAD_CLASSIC_REAL D000,D100,D010,D110,D001,D101,D011,D111;
};

RAD_CLASSIC_BLOCK_HD inline RAD_CLASSIC_REAL PositiveCornerSum(RAD_CLASSIC_REAL t, RAD_CLASSIC_REAL distance, RAD_CLASSIC_REAL transverse_squared)
{
    // Rationalize distance+t on the side where the two terms nearly cancel.
    return t < RAD_CLASSIC_VALUE(0.) ? transverse_squared/(distance-t) : t+distance;
}

// The argument of (1+i*a)(1+i*b) is the sum of the two principal
// arctangents. If both pair angles lie strictly within +/- pi/2, their
// sum also lies on the principal branch and takes just one atan2.
RAD_CLASSIC_BLOCK_HD inline RAD_CLASSIC_REAL FourCornerAngles(RAD_CLASSIC_REAL a, RAD_CLASSIC_REAL b, RAD_CLASSIC_REAL c, RAD_CLASSIC_REAL d)
{
    const RAD_CLASSIC_REAL real_ab = RAD_CLASSIC_VALUE(1.)-a*b, imag_ab = a+b;
    const RAD_CLASSIC_REAL real_cd = RAD_CLASSIC_VALUE(1.)-c*d, imag_cd = c+d;
    if(real_ab > RAD_CLASSIC_VALUE(0.) && real_cd > RAD_CLASSIC_VALUE(0.)) {
        return std::atan2(imag_ab*real_cd+real_ab*imag_cd,
                          real_ab*real_cd-imag_ab*imag_cd);
    }
    return std::atan2(imag_ab,real_ab)+std::atan2(imag_cd,real_cd);
}

RAD_CLASSIC_BLOCK_HD inline BlockMoments CurrentBlockMoments(BlockCorners corners)
{
    const auto [x0,x1,y0,y1,z0,z1] = corners;
    RAD_CLASSIC_REAL x0e2 = x0*x0, x1e2 = x1*x1;
    RAD_CLASSIC_REAL y0e2 = y0*y0, y1e2 = y1*y1;
    RAD_CLASSIC_REAL z0e2 = z0*z0, z1e2 = z1*z1;

    RAD_CLASSIC_REAL D000 = sqrt(x0e2+y0e2+z0e2);
    RAD_CLASSIC_REAL D100 = sqrt(x1e2+y0e2+z0e2);
    RAD_CLASSIC_REAL D010 = sqrt(x0e2+y1e2+z0e2);
    RAD_CLASSIC_REAL D110 = sqrt(x1e2+y1e2+z0e2);
    RAD_CLASSIC_REAL D001 = sqrt(x0e2+y0e2+z1e2);
    RAD_CLASSIC_REAL D101 = sqrt(x1e2+y0e2+z1e2);
    RAD_CLASSIC_REAL D011 = sqrt(x0e2+y1e2+z1e2);
    RAD_CLASSIC_REAL D111 = sqrt(x1e2+y1e2+z1e2);

    // Use the same signed principal angles on both sides of the block.
    const Vec3 T0{
        FourCornerAngles(y0*z0/(x0*D000), -y0*z1/(x0*D001), -y1*z0/(x0*D010), +y1*z1/(x0*D011)),
        FourCornerAngles(x0*z0/(y0*D000), -x0*z1/(y0*D001), -x1*z0/(y0*D100), +x1*z1/(y0*D101)),
        FourCornerAngles(x0*y0/(z0*D000), -x1*y0/(z0*D100), -x0*y1/(z0*D010), +x1*y1/(z0*D110))
    };
    const Vec3 T1{
        FourCornerAngles(-y0*z0/(x1*D100), +y0*z1/(x1*D101), +y1*z0/(x1*D110), -y1*z1/(x1*D111)),
        FourCornerAngles(-x0*z0/(y1*D010), +x0*z1/(y1*D011), +x1*z0/(y1*D110), -x1*z1/(y1*D111)),
        FourCornerAngles(-x0*y0/(z1*D001), +x1*y0/(z1*D101), +x0*y1/(z1*D011), -x1*y1/(z1*D111))
    };

    const RAD_CLASSIC_REAL z0plD100 = PositiveCornerSum(z0, D100, x1e2 + y0e2);
    const RAD_CLASSIC_REAL z1plD101 = PositiveCornerSum(z1, D101, x1e2 + y0e2);
    const RAD_CLASSIC_REAL z1plD001 = PositiveCornerSum(z1, D001, x0e2 + y0e2);
    const RAD_CLASSIC_REAL z0plD000 = PositiveCornerSum(z0, D000, x0e2 + y0e2);
    const RAD_CLASSIC_REAL z0plD010 = PositiveCornerSum(z0, D010, x0e2 + y1e2);
    const RAD_CLASSIC_REAL z1plD011 = PositiveCornerSum(z1, D011, x0e2 + y1e2);
    const RAD_CLASSIC_REAL z1plD111 = PositiveCornerSum(z1, D111, x1e2 + y1e2);
    const RAD_CLASSIC_REAL z0plD110 = PositiveCornerSum(z0, D110, x1e2 + y1e2);

    const RAD_CLASSIC_REAL y0plD100 = PositiveCornerSum(y0, D100, x1e2 + z0e2);
    const RAD_CLASSIC_REAL y1plD110 = PositiveCornerSum(y1, D110, x1e2 + z0e2);
    const RAD_CLASSIC_REAL y1plD010 = PositiveCornerSum(y1, D010, x0e2 + z0e2);
    const RAD_CLASSIC_REAL y0plD000 = PositiveCornerSum(y0, D000, x0e2 + z0e2);
    const RAD_CLASSIC_REAL y0plD001 = PositiveCornerSum(y0, D001, x0e2 + z1e2);
    const RAD_CLASSIC_REAL y1plD011 = PositiveCornerSum(y1, D011, x0e2 + z1e2);
    const RAD_CLASSIC_REAL y1plD111 = PositiveCornerSum(y1, D111, x1e2 + z1e2);
    const RAD_CLASSIC_REAL y0plD101 = PositiveCornerSum(y0, D101, x1e2 + z1e2);

    const RAD_CLASSIC_REAL x0plD010 = PositiveCornerSum(x0, D010, y1e2 + z0e2);
    const RAD_CLASSIC_REAL x1plD110 = PositiveCornerSum(x1, D110, y1e2 + z0e2);
    const RAD_CLASSIC_REAL x1plD100 = PositiveCornerSum(x1, D100, y0e2 + z0e2);
    const RAD_CLASSIC_REAL x0plD000 = PositiveCornerSum(x0, D000, y0e2 + z0e2);
    const RAD_CLASSIC_REAL x0plD001 = PositiveCornerSum(x0, D001, y0e2 + z1e2);
    const RAD_CLASSIC_REAL x1plD101 = PositiveCornerSum(x1, D101, y0e2 + z1e2);
    const RAD_CLASSIC_REAL x1plD111 = PositiveCornerSum(x1, D111, y1e2 + z1e2);
    const RAD_CLASSIC_REAL x0plD011 = PositiveCornerSum(x0, D011, y1e2 + z1e2);

    RAD_CLASSIC_REAL z0plD100_di_z1plD101 = z0plD100/z1plD101;
    RAD_CLASSIC_REAL z1plD001_di_z0plD000 = z1plD001/z0plD000;
    RAD_CLASSIC_REAL z0plD010_di_z1plD011 = z0plD010/z1plD011;
    RAD_CLASSIC_REAL z1plD111_di_z0plD110 = z1plD111/z0plD110;
    RAD_CLASSIC_REAL y0plD100_di_y1plD110 = y0plD100/y1plD110;
    RAD_CLASSIC_REAL y1plD010_di_y0plD000 = y1plD010/y0plD000;
    RAD_CLASSIC_REAL y0plD001_di_y1plD011 = y0plD001/y1plD011;
    RAD_CLASSIC_REAL y1plD111_di_y0plD101 = y1plD111/y0plD101;
    RAD_CLASSIC_REAL x0plD010_di_x1plD110 = x0plD010/x1plD110;
    RAD_CLASSIC_REAL x1plD100_di_x0plD000 = x1plD100/x0plD000;
    RAD_CLASSIC_REAL x0plD001_di_x1plD101 = x0plD001/x1plD101;
    RAD_CLASSIC_REAL x1plD111_di_x0plD011 = x1plD111/x0plD011;

    RAD_CLASSIC_REAL ln_z0plD100_di_z1plD101, ln_z1plD001_di_z0plD000, ln_z0plD010_di_z1plD011, ln_z1plD111_di_z0plD110,
           ln_y0plD100_di_y1plD110, ln_y1plD010_di_y0plD000, ln_y0plD001_di_y1plD011, ln_y1plD111_di_y0plD101,
           ln_x0plD010_di_x1plD110, ln_x1plD100_di_x0plD000, ln_x0plD001_di_x1plD101, ln_x1plD111_di_x0plD011;

    ln_z0plD100_di_z1plD101 = log(z0plD100_di_z1plD101);
    ln_z1plD001_di_z0plD000 = log(z1plD001_di_z0plD000);
    ln_z0plD010_di_z1plD011 = log(z0plD010_di_z1plD011);
    ln_z1plD111_di_z0plD110 = log(z1plD111_di_z0plD110);
    ln_y0plD100_di_y1plD110 = log(y0plD100_di_y1plD110);
    ln_y1plD010_di_y0plD000 = log(y1plD010_di_y0plD000);
    ln_y0plD001_di_y1plD011 = log(y0plD001_di_y1plD011);
    ln_y1plD111_di_y0plD101 = log(y1plD111_di_y0plD101);
    ln_x0plD010_di_x1plD110 = log(x0plD010_di_x1plD110);
    ln_x1plD100_di_x0plD000 = log(x1plD100_di_x0plD000);
    ln_x0plD001_di_x1plD101 = log(x0plD001_di_x1plD101);
    ln_x1plD111_di_x0plD011 = log(x1plD111_di_x0plD011);

    Vec3 BufVect{x0*T0.x + x1*T1.x
                     +y0*(ln_z0plD100_di_z1plD101+ln_z1plD001_di_z0plD000)
                     +y1*(ln_z0plD010_di_z1plD011+ln_z1plD111_di_z0plD110)
                     +z0*(ln_y0plD100_di_y1plD110+ln_y1plD010_di_y0plD000)
                     +z1*(ln_y0plD001_di_y1plD011+ln_y1plD111_di_y0plD101),
                      y0*T0.y + y1*T1.y
                     +x0*(ln_z0plD010_di_z1plD011+ln_z1plD001_di_z0plD000)
                     +x1*(ln_z0plD100_di_z1plD101+ln_z1plD111_di_z0plD110)
                     +z0*(ln_x0plD010_di_x1plD110+ln_x1plD100_di_x0plD000)
                     +z1*(ln_x0plD001_di_x1plD101+ln_x1plD111_di_x0plD011),
                      z0*T0.z + z1*T1.z
                     +y0*(ln_x0plD001_di_x1plD101+ln_x1plD100_di_x0plD000)
                     +y1*(ln_x0plD010_di_x1plD110+ln_x1plD111_di_x0plD011)
                     +x0*(ln_y0plD001_di_y1plD011+ln_y1plD010_di_y0plD000)
                     +x1*(ln_y0plD100_di_y1plD110+ln_y1plD111_di_y0plD101)};
    return {BufVect,D000,D100,D010,D110,D001,D101,D011,D111};
}

RAD_CLASSIC_BLOCK_HD inline Vec3 CurrentBlockField(Vec3 J, Vec3 integral)
{
    const RAD_CLASSIC_REAL scale = RAD_CLASSIC_VALUE(1.)/RAD_CLASSIC_VALUE(4.)/RAD_CLASSIC_VALUE(3.141592653589793238);
    return {scale*(J.y*integral.z-J.z*integral.y),
            scale*(J.z*integral.x-J.x*integral.z),
            scale*(J.x*integral.y-J.y*integral.x)};
}

} // namespace RAD_CLASSIC_NAMESPACE

#undef RAD_CLASSIC_VALUE
#undef RAD_CLASSIC_REAL
#undef RAD_CLASSIC_NAMESPACE
#undef RAD_CLASSIC_BLOCK_HD
#endif
