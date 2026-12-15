#pragma once

#include "rad_classic_field_kernel.h"

#ifdef __CUDACC__
#define RAD_CLASSIC_BLOCK_HD __host__ __device__
#else
#define RAD_CLASSIC_BLOCK_HD
#endif

namespace rad_classic_field {

struct LengthRepair {
    double absolute, relative, zero;
    bool enabled;

    RAD_CLASSIC_BLOCK_HD double Magnitude(double value) const
    {
        if(!enabled) return 0.;
        const double from_relative = relative * value;
        const double maximum = from_relative < absolute ? absolute : from_relative;
        return value != 0. ? maximum : (maximum < zero ? zero : maximum);
    }
};

struct BlockCorners { double x0,x1,y0,y1,z0,z1; };

RAD_CLASSIC_BLOCK_HD inline BlockCorners CurrentBlockCorners(
    Vec3 point, Vec3 center, Vec3 dimensions, LengthRepair repair)
{
    Vec3 P_min_CenPo = {point.x-center.x, point.y-center.y, point.z-center.z};

    const double dConst1 = 0.5;
    Vec3 HalfDim = {dConst1*dimensions.x, dConst1*dimensions.y, dConst1*dimensions.z};

    struct { double x[2],y[2],z[2];} BfSt;
    for(int ii=0; ii<=1; ii++)
    {
        int Eps=ii*2-1;
        BfSt.x[ii] = -P_min_CenPo.x+Eps*HalfDim.x;
        BfSt.y[ii] = -P_min_CenPo.y+Eps*HalfDim.y;
        BfSt.z[ii] = -P_min_CenPo.z+Eps*HalfDim.z;

// Artificial shift of an observation point a bit right of the block's border
// if the point is exactly on the boarder (to avoid "divide by zero" error):
        if(BfSt.x[ii]==0.) BfSt.x[ii] = repair.Magnitude(HalfDim.x);
        if(BfSt.y[ii]==0.) BfSt.y[ii] = repair.Magnitude(HalfDim.y);
        if(BfSt.z[ii]==0.) BfSt.z[ii] = repair.Magnitude(HalfDim.z);
    }

    return {BfSt.x[0], BfSt.x[1], BfSt.y[0], BfSt.y[1], BfSt.z[0], BfSt.z[1]};
}

struct BlockMoments {
    Vec3 integral;
    double D000,D100,D010,D110,D001,D101,D011,D111;
};

RAD_CLASSIC_BLOCK_HD inline double Absolute(double x) { return x < 0. ? -x : x; }

RAD_CLASSIC_BLOCK_HD inline double AddArcTangents(double x, double y, double& turns)
{
    double denominator = 1.-x*y;
    if(denominator == 0.) denominator = 1.e-50;
    turns = (denominator > 0. ? 0. : 1.) * (x < 0. ? -1. : 1.);
    return (x+y)/denominator;
}

RAD_CLASSIC_BLOCK_HD inline BlockMoments CurrentBlockMoments(BlockCorners corners, LengthRepair repair)
{
    const auto [x0,x1,y0,y1,z0,z1] = corners;
    double x0e2 = x0*x0, x1e2 = x1*x1;
    double y0e2 = y0*y0, y1e2 = y1*y1;
    double z0e2 = z0*z0, z1e2 = z1*z1;

    double D000 = sqrt(x0e2+y0e2+z0e2);
    double D100 = sqrt(x1e2+y0e2+z0e2);
    double D010 = sqrt(x0e2+y1e2+z0e2);
    double D110 = sqrt(x1e2+y1e2+z0e2);
    double D001 = sqrt(x0e2+y0e2+z1e2);
    double D101 = sqrt(x1e2+y0e2+z1e2);
    double D011 = sqrt(x0e2+y1e2+z1e2);
    double D111 = sqrt(x1e2+y1e2+z1e2);

    const double Pi = 3.141592653589793238;
    double PiMult1, PiMult2, PiMult3;
    PiMult1 = PiMult2 = PiMult3 = 0.;

    Vec3 T0{}, T1{};
    T0.x = atan(AddArcTangents(AddArcTangents(y0*z0/(x0*D000), -y0*z1/(x0*D001), PiMult1),
                           AddArcTangents(-y1*z0/(x0*D010), y1*z1/(x0*D011), PiMult2), PiMult3))+Pi*(PiMult1+PiMult2+PiMult3);
    T1.x = atan(AddArcTangents(AddArcTangents(-y0*z0/(x1*D100), y0*z1/(x1*D101), PiMult1),
                           AddArcTangents(y1*z0/(x1*D110), -y1*z1/(x1*D111), PiMult2), PiMult3))+Pi*(PiMult1+PiMult2+PiMult3);
    T0.y = atan(AddArcTangents(AddArcTangents(x0*z0/(y0*D000), -x0*z1/(y0*D001), PiMult1),
                           AddArcTangents(-x1*z0/(y0*D100), x1*z1/(y0*D101), PiMult2), PiMult3))+Pi*(PiMult1+PiMult2+PiMult3);
    T1.y = atan(AddArcTangents(AddArcTangents(-x0*z0/(y1*D010), x0*z1/(y1*D011), PiMult1),
                           AddArcTangents(x1*z0/(y1*D110), -x1*z1/(y1*D111), PiMult2), PiMult3))+Pi*(PiMult1+PiMult2+PiMult3);
    T0.z = atan(AddArcTangents(AddArcTangents(x0*y0/(z0*D000), -x1*y0/(z0*D100), PiMult1),
                           AddArcTangents(-x0*y1/(z0*D010), x1*y1/(z0*D110), PiMult2), PiMult3))+Pi*(PiMult1+PiMult2+PiMult3);
    T1.z = atan(AddArcTangents(AddArcTangents(-x0*y0/(z1*D001), x1*y0/(z1*D101), PiMult1),
                           AddArcTangents(x0*y1/(z1*D011), -x1*y1/(z1*D111), PiMult2), PiMult3))+Pi*(PiMult1+PiMult2+PiMult3);

    double AbsRandD000 = 10.*repair.Magnitude(D000);
    double AbsRandD010 = 10.*repair.Magnitude(D010);
    double AbsRandD001 = 10.*repair.Magnitude(D001);
    double AbsRandD011 = 10.*repair.Magnitude(D011);
    double AbsRandD100 = 10.*repair.Magnitude(D100);
    double AbsRandD110 = 10.*repair.Magnitude(D110);
    double AbsRandD101 = 10.*repair.Magnitude(D101);
    double AbsRandD111 = 10.*repair.Magnitude(D111);

    double z0plD100 = z0+D100; if(z0plD100 < AbsRandD100) z0plD100 = 0.5*(x1e2 + y0e2)/Absolute(z0);
    double z1plD101 = z1+D101; if(z1plD101 < AbsRandD101) z1plD101 = 0.5*(x1e2 + y0e2)/Absolute(z1);
    double z1plD001 = z1+D001; if(z1plD001 < AbsRandD001) z1plD001 = 0.5*(x0e2 + y0e2)/Absolute(z1);
    double z0plD000 = z0+D000; if(z0plD000 < AbsRandD000) z0plD000 = 0.5*(x0e2 + y0e2)/Absolute(z0);
    double z0plD010 = z0+D010; if(z0plD010 < AbsRandD010) z0plD010 = 0.5*(x0e2 + y1e2)/Absolute(z0);
    double z1plD011 = z1+D011; if(z1plD011 < AbsRandD011) z1plD011 = 0.5*(x0e2 + y1e2)/Absolute(z1);
    double z1plD111 = z1+D111; if(z1plD111 < AbsRandD111) z1plD111 = 0.5*(x1e2 + y1e2)/Absolute(z1);
    double z0plD110 = z0+D110; if(z0plD110 < AbsRandD110) z0plD110 = 0.5*(x1e2 + y1e2)/Absolute(z0);

    double y0plD100 = y0+D100; if(y0plD100 < AbsRandD100) y0plD100 = 0.5*(x1e2 + z0e2)/Absolute(y0);
    double y1plD110 = y1+D110; if(y1plD110 < AbsRandD110) y1plD110 = 0.5*(x1e2 + z0e2)/Absolute(y1);
    double y1plD010 = y1+D010; if(y1plD010 < AbsRandD010) y1plD010 = 0.5*(x0e2 + z0e2)/Absolute(y1);
    double y0plD000 = y0+D000; if(y0plD000 < AbsRandD000) y0plD000 = 0.5*(x0e2 + z0e2)/Absolute(y0);
    double y0plD001 = y0+D001; if(y0plD001 < AbsRandD001) y0plD001 = 0.5*(x0e2 + z1e2)/Absolute(y0);
    double y1plD011 = y1+D011; if(y1plD011 < AbsRandD011) y1plD011 = 0.5*(x0e2 + z1e2)/Absolute(y1);
    double y1plD111 = y1+D111; if(y1plD111 < AbsRandD111) y1plD111 = 0.5*(x1e2 + z1e2)/Absolute(y1);
    double y0plD101 = y0+D101; if(y0plD101 < AbsRandD101) y0plD101 = 0.5*(x1e2 + z1e2)/Absolute(y0);

    double x0plD010 = x0+D010; if(x0plD010 < AbsRandD010) x0plD010 = 0.5*(y1e2 + z0e2)/Absolute(x0);
    double x1plD110 = x1+D110; if(x1plD110 < AbsRandD110) x1plD110 = 0.5*(y1e2 + z0e2)/Absolute(x1);
    double x1plD100 = x1+D100; if(x1plD100 < AbsRandD100) x1plD100 = 0.5*(y0e2 + z0e2)/Absolute(x1);
    double x0plD000 = x0+D000; if(x0plD000 < AbsRandD000) x0plD000 = 0.5*(y0e2 + z0e2)/Absolute(x0);
    double x0plD001 = x0+D001; if(x0plD001 < AbsRandD001) x0plD001 = 0.5*(y0e2 + z1e2)/Absolute(x0);
    double x1plD101 = x1+D101; if(x1plD101 < AbsRandD101) x1plD101 = 0.5*(y0e2 + z1e2)/Absolute(x1);
    double x1plD111 = x1+D111; if(x1plD111 < AbsRandD111) x1plD111 = 0.5*(y1e2 + z1e2)/Absolute(x1);
    double x0plD011 = x0+D011; if(x0plD011 < AbsRandD011) x0plD011 = 0.5*(y1e2 + z1e2)/Absolute(x0);

    double z0plD100_di_z1plD101 = z0plD100/z1plD101;
    double z1plD001_di_z0plD000 = z1plD001/z0plD000;
    double z0plD010_di_z1plD011 = z0plD010/z1plD011;
    double z1plD111_di_z0plD110 = z1plD111/z0plD110;
    double y0plD100_di_y1plD110 = y0plD100/y1plD110;
    double y1plD010_di_y0plD000 = y1plD010/y0plD000;
    double y0plD001_di_y1plD011 = y0plD001/y1plD011;
    double y1plD111_di_y0plD101 = y1plD111/y0plD101;
    double x0plD010_di_x1plD110 = x0plD010/x1plD110;
    double x1plD100_di_x0plD000 = x1plD100/x0plD000;
    double x0plD001_di_x1plD101 = x0plD001/x1plD101;
    double x1plD111_di_x0plD011 = x1plD111/x0plD011;

    double ln_z0plD100_di_z1plD101, ln_z1plD001_di_z0plD000, ln_z0plD010_di_z1plD011, ln_z1plD111_di_z0plD110,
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
    const double scale = 1./4./3.141592653589793238;
    return {scale*(J.y*integral.z-J.z*integral.y),
            scale*(J.z*integral.x-J.x*integral.z),
            scale*(J.x*integral.y-J.y*integral.x)};
}

} // namespace rad_classic_field

#undef RAD_CLASSIC_BLOCK_HD
