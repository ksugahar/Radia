// TET BDM1/BDM2 charge Gram generated on the device from host geometry,
// charge monomials and reference rules. The entry dispatch mirrors the CPU
// HighOrderTetEntryStrategy: well-separated pairs take the low double rule, and
// each mirror or cyclic image folds its own term after the direct one (see
// flatImageTerm). Affine: self and touching pairs of affine P1 hosts the shared
// graded outer rule (CPU P1TouchHosts/P1TouchEntryValue); other pairs the
// exact analytic moment potentials on the outer rule. Curved P2: touching
// hosts (shared edge, or a shared vertex with a face) the symmetrized curved
// Duffy potentials, other near pairs the one-sided high-rule tensor product
// (CPU direct curved block); P1TouchHosts is off for curved, as on the CPU. Only
// primitives cross to the device; the Gram is written into the resident
// deferred dense leaf (or the ACA leaves of hdiv_flat_aca.cuh) and never
// leaves the device.
#pragma once
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include "hmatrix_resident.cuh"
#include "hdiv_p1_diagonal_input.hpp"
#define RADIA_P1_KERNEL __device__
#define RADIA_P1_FIELD rad_hdiv_cuda
#include "hdiv_p1_diagonal_math.inc"
#undef RADIA_P1_FIELD
#undef RADIA_P1_KERNEL
#include "hdiv_hex_gram.cuh"
namespace radia_hmatrix_cuda {
inline std::size_t flatSum(std::size_t a,std::size_t b){
    if(a>std::numeric_limits<std::size_t>::max()-b)throw std::overflow_error("Flat device byte count overflow");return a+b;}
// Checked image rows of the Gram, the CPU constructor and SetImageRotations contract: an empty angle list is a
// mirror-only list; every other list has one finite angle per mask and is closed under inversion with equal signs,
// because each image is symmetrized with its transpose. The identity would double the direct term. Host-side only.
inline HostVector<HexImage> flatImageRows(const HostVector<int>& masks,const HostVector<double>& signs,const HostVector<double>& angles){
    const auto n=masks.size();
    HostVector<HexImage> rows{HostFaultAllocator<HexImage>("hex.images")};
    if(signs.size()!=n)throw std::invalid_argument("image_masks and image_signs size mismatch");
    if(n>std::size_t(hexMaxImages))throw std::invalid_argument("Device charge Gram supports at most 63 images, as the CPU route");
    if(!angles.empty()&&angles.size()!=n)throw std::invalid_argument("Image rotation angles must have the same length as image_masks");
    for(std::size_t i=0;i<n;++i){const double angle=angles.empty()?0.0:angles[i];
        if(masks[i]<0||masks[i]>7)throw std::invalid_argument("Image mask must be in 0..7");
        if(!std::isfinite(signs[i])||signs[i]==0.0)throw std::invalid_argument("Image signs must be finite and nonzero");
        if(!std::isfinite(angle))throw std::invalid_argument("Image rotation angles must be finite");
        if(masks[i]==0&&angle==0.0)throw std::invalid_argument("An image with mask 0 and rotation angle 0 is the identity: it would double the direct term");
        HexImage row{};for(int k=0;k<3;++k)row.flip[k]=(masks[i]>>k)&1?-1.0:1.0;
        row.c=std::cos(angle);row.s=std::sin(angle);row.ci=std::cos(-angle);row.si=std::sin(-angle);row.sign=signs[i];row.rotated=angle!=0.0?1.0:0.0;
        rows.push_back(row);}
    if(!angles.empty()){
        auto matrix=[&](std::size_t i,double m[9]){const auto& r=rows[i];
            m[0]=r.flip[0]*r.c;m[1]=-r.flip[0]*r.s;m[2]=0.0;m[3]=r.flip[1]*r.s;m[4]=r.flip[1]*r.c;m[5]=0.0;m[6]=0.0;m[7]=0.0;m[8]=r.flip[2];};
        for(std::size_t i=0;i<n;++i){double a[9];matrix(i,a);bool found=false;
            for(std::size_t j=0;j<n&&!found;++j){if(rows[j].sign!=rows[i].sign)continue;double b[9];matrix(j,b);double error=0.0;
                for(int r=0;r<3;++r)for(int c=0;c<3;++c)error=std::max(error,std::fabs(b[3*c+r]-a[3*r+c]));
                found=error<1e-12;}
            if(!found)throw std::invalid_argument("Image rotations must be closed under inversion with matching signs (image "+std::to_string(i)+" has no inverse partner in the list); pass the complete cyclic group");}}
    return rows;
}
struct FlatRulePoint {double xi[3],weight;};
static_assert(sizeof(FlatRulePoint)==32,"hdiv_gpu._RULE_ROW_BYTES ledger contract");
struct FlatCharge {
    double vertices[12],inverse[9],center[3],polyCenter[3],size,a,b[3],c[9];
    int kind,host,expo[3],degree,numbers[4];
};
struct FlatTransfer {const char* payload;const char* direction;std::size_t bytes;};
struct FlatBlock {
    HostVector<double> cells{HostFaultAllocator<double>("flat.cells")},faces{HostFaultAllocator<double>("flat.faces")};
    HostVector<int> host{HostFaultAllocator<int>("flat.host")},kind{HostFaultAllocator<int>("flat.kind")},expo{HostFaultAllocator<int>("flat.expo")};
    HostVector<FlatRulePoint> tet{HostFaultAllocator<FlatRulePoint>("flat.tet")},tri{HostFaultAllocator<FlatRulePoint>("flat.tri")},
        tetLow{HostFaultAllocator<FlatRulePoint>("flat.tet-low")},triLow{HostFaultAllocator<FlatRulePoint>("flat.tri-low")};
    double farFactor=1e30;
    bool fp32Pairs=false;
    // Curved P2 hosts: cells/faces hold 10/6 P2 nodes, mesh vertex numbers
    // decide touching and (gl,gw) is the [0,1] Duffy Gauss rule.
    bool curved=false;
    HostVector<double> gl{HostFaultAllocator<double>("flat.gl")},gw{HostFaultAllocator<double>("flat.gw")};
    // Rules (xi, weight) of the curved charge map; the field needs them to return to reference charges.
    HostVector<double> cellMassRule{HostFaultAllocator<double>("flat.cell-mass-rule")},faceMassRule{HostFaultAllocator<double>("flat.face-mass-rule")};
    HostVector<int> cellNumbers{HostFaultAllocator<int>("flat.cell-numbers")},faceNumbers{HostFaultAllocator<int>("flat.face-numbers")};
    // HEX hosts: cells/faces hold the 27/9-node Q2 lattices, charges are
    // reference monomials grouped by host, and the four [0,1] Gauss rules
    // (outer tensor, radial inner, pair product, affine pair product) with the
    // near band and the radial reach of the CPU hex Gram.
    bool hex=false;double nearGrade=1.0,farInner=1.0,innerSwitch=0.0;
    // Mirror and cyclic images of the HEX Gram, in the CPU order (flatImageRows checks them).
    HostVector<HexImage> images{HostFaultAllocator<HexImage>("hex.images")};
    // Mixed mesh: one radia_hdiv_typed::HostType per host, cells then faces; hex is also set and the lattices are the host maps.
    HostVector<int> hostTypes{HostFaultAllocator<int>("hex.host-types")};
    HostVector<double> ruleOut{HostFaultAllocator<double>("hex.out")},ruleOutW{HostFaultAllocator<double>("hex.out-w")},
        ruleIn{HostFaultAllocator<double>("hex.in")},ruleInW{HostFaultAllocator<double>("hex.in-w")},
        rulePair{HostFaultAllocator<double>("hex.pair")},rulePairW{HostFaultAllocator<double>("hex.pair-w")},
        rulePairAffine{HostFaultAllocator<double>("hex.pair-affine")},rulePairAffineW{HostFaultAllocator<double>("hex.pair-affine-w")},
        ruleNear{HostFaultAllocator<double>("hex.near")},ruleNearW{HostFaultAllocator<double>("hex.near-w")},
        ruleInSelf{HostFaultAllocator<double>("hex.in-self")},ruleInSelfW{HostFaultAllocator<double>("hex.in-self-w")},
        ruleNearCell{HostFaultAllocator<double>("hex.near-cell")},ruleNearCellW{HostFaultAllocator<double>("hex.near-cell-w")},
        ruleTangent{HostFaultAllocator<double>("hex.tangent")},ruleTangentW{HostFaultAllocator<double>("hex.tangent-w")},
        ruleFar[hexFarLevels]={HostVector<double>{HostFaultAllocator<double>("hex.far-1")},HostVector<double>{HostFaultAllocator<double>("hex.far-2")},HostVector<double>{HostFaultAllocator<double>("hex.far-3")}},
        ruleFarW[hexFarLevels]={HostVector<double>{HostFaultAllocator<double>("hex.far-1-w")},HostVector<double>{HostFaultAllocator<double>("hex.far-2-w")},HostVector<double>{HostFaultAllocator<double>("hex.far-3-w")}};
    double farRatio[hexFarLevels]={0.0,0.0,0.0};
    std::size_t charges()const{return host.size();}
    std::size_t cellStride()const{return hex?81:curved?30:12;}
    std::size_t faceStride()const{return hex?27:curved?18:9;}
    std::size_t cellCount()const{return cells.size()/cellStride();}
    std::size_t faceCount()const{return faces.size()/faceStride();}
    void validate()const{
        const auto n=host.size();
        // CPU diagnostic knobs that change the TET image dispatch have no device route.
        if(!images.empty()&&!hex)for(const char* knob:{"RADIA_HDIV_DISABLE_HO_IMAGE_BLOCK","RADIA_HDIV_DISABLE_HO_IMAGE_FAR"}){const char* value=std::getenv(knob);
            if(value&&value[0]!='\0'&&value[0]!='0')throw std::invalid_argument(std::string(knob)+" has no device TET Gram route");}
        // Charge, cell and face indices are int32 on both sides of the binding.
        if(!n||n>std::size_t(INT_MAX)||kind.size()!=n||expo.size()!=3*n||cells.size()%cellStride()||faces.size()%faceStride()||
           cellCount()>std::size_t(INT_MAX)||faceCount()>std::size_t(INT_MAX))
            throw std::invalid_argument("Flat charge payload shape mismatch");
        if(hex){validateHex();return;}
        if(curved){
            if(gl.empty()||gl.size()>64||gw.size()!=gl.size()||cellNumbers.size()!=4*cellCount()||faceNumbers.size()!=3*faceCount())
                throw std::invalid_argument("Curved charge geometry requires 4/3 vertex numbers per host and one Duffy rule of 1..64 points");
            for(std::size_t k=0;k<gl.size();++k)if(!std::isfinite(gl[k])||!std::isfinite(gw[k])||!(gl[k]>0)||!(gl[k]<1)||!(gw[k]>0))
                throw std::invalid_argument("Curved Duffy rule requires interior [0,1] points and positive weights");
            for(const auto* numbers:{&cellNumbers,&faceNumbers})for(int v:*numbers)if(v<0)throw std::invalid_argument("Curved host vertex numbers must be nonnegative");
        }else if(!gl.empty()||!gw.empty()||!cellNumbers.empty()||!faceNumbers.empty())
            throw std::invalid_argument("Affine charge geometry takes no curved Duffy rule or vertex numbers");
        if(tet.empty()||tri.empty()||tet.size()>4096||tri.size()>4096||tetLow.size()>4096||triLow.size()>4096)
            throw std::invalid_argument("Flat reference rule size outside budget");
        if(!(farFactor>0)||std::isnan(farFactor))throw std::invalid_argument("Invalid far-pair factor");
        if(farFactor<1e29&&(tetLow.empty()||triLow.empty()))throw std::invalid_argument("Far split requires both low rules");
        for(const auto* rule:{&tet,&tri,&tetLow,&triLow})for(const auto& q:*rule)
            if(!std::isfinite(q.xi[0])||!std::isfinite(q.xi[1])||!std::isfinite(q.xi[2])||!std::isfinite(q.weight))
                throw std::invalid_argument("Nonfinite reference rule");
        for(const auto* coordinates:{&cells,&faces})for(double v:*coordinates)
            if(!std::isfinite(v))throw std::invalid_argument("Nonfinite flat charge geometry");
        // Per-component exponent bounds come before any sum, so no exponent can overflow a degree.
        const std::size_t cellTotal=cellCount(),faceTotal=faceCount();
        for(std::size_t a=0;a<n;++a){
            const int k=kind[a],h=host[a],limit=k==0?1:2;
            if((k!=0&&k!=1)||h<0||std::size_t(h)>=(k==0?cellTotal:faceTotal))
                throw std::invalid_argument("Flat charge kind or host index out of range");
            for(int c=0;c<3;++c)if(expo[3*a+c]<0||expo[3*a+c]>limit)
                throw std::invalid_argument("Flat charge exponent outside BDM1/BDM2 support");
            if((k==1&&expo[3*a+2]!=0)||expo[3*a]+expo[3*a+1]+expo[3*a+2]>limit)
                throw std::invalid_argument("Flat device Gram supports cell degree <= 1 and face degree <= 2 only");
        }
        // One density per monomial and host: the pair blocks and their queue are sized for it.
        HostVector<std::uint64_t> densities{HostFaultAllocator<std::uint64_t>("flat.densities")};densities.reserve(n);
        for(std::size_t a=0;a<n;++a)densities.push_back(64*(2*std::uint64_t(host[a])+kind[a])+16*expo[3*a]+4*expo[3*a+1]+expo[3*a+2]);
        std::sort(densities.begin(),densities.end());
        if(std::adjacent_find(densities.begin(),densities.end())!=densities.end())throw std::invalid_argument("Flat charge repeats a monomial of its host");
        // The device has no one-sided far rule; that diagnostic route stays CPU-only.
        const char* oneSided=std::getenv("RADIA_HDIV_HO_FAR_ONESIDED");
        if(oneSided&&oneSided[0]!='\0'&&oneSided[0]!='0')
            throw std::invalid_argument("RADIA_HDIV_HO_FAR_ONESIDED has no device Gram route");
    }
    void validateHex()const{
        if(curved||!tet.empty()||!tri.empty()||!tetLow.empty()||!triLow.empty()||farFactor<1e29||!gl.empty()||!gw.empty()||
           !cellNumbers.empty()||!faceNumbers.empty())
            throw std::invalid_argument("HEX charge geometry takes no TET rules, far split, curved Duffy rule or vertex numbers");
        for(const auto* rule:{&ruleOut,&ruleIn,&rulePair,&rulePairAffine}){const auto& w=rule==&ruleOut?ruleOutW:rule==&ruleIn?ruleInW:rule==&rulePair?rulePairW:rulePairAffineW;
            if(rule->empty()||rule->size()>std::size_t(hexRuleCap)||w.size()!=rule->size())throw std::invalid_argument("HEX rules require 1..16 Gauss points each");
            for(std::size_t k=0;k<rule->size();++k)if(!std::isfinite((*rule)[k])||!std::isfinite(w[k])||!((*rule)[k]>0)||!((*rule)[k]<1)||!(w[k]>0))
                throw std::invalid_argument("HEX rules require interior [0,1] points and positive weights");}
        if(rulePair.size()<2||rulePairAffine.size()<2)throw std::invalid_argument("HEX pair rules require at least 2 points");
        if(!std::isfinite(nearGrade)||!(nearGrade>0)||!std::isfinite(farInner)||!(farInner>0))throw std::invalid_argument("HEX near band and radial reach must be positive");
        for(const auto* coordinates:{&cells,&faces})for(double v:*coordinates)if(!std::isfinite(v))throw std::invalid_argument("Nonfinite HEX host lattice");
        const std::size_t cellTotal=cellCount(),faceTotal=faceCount();int order=1;const bool typed=!hostTypes.empty();
        if(typed){if(hostTypes.size()!=cellTotal+faceTotal)throw std::invalid_argument("Mixed charge Gram takes one host type per host");
            for(std::size_t g=0;g<hostTypes.size();++g){const int t=hostTypes[g];using namespace radia_hdiv_typed;
                if(g<cellTotal?(t!=hexHost&&t!=tetHost&&t!=pyramidHost):(t!=quadHost&&t!=triHost))throw std::invalid_argument("Mixed host type out of range for its host kind");}}
        for(std::size_t a=0;a<charges();++a){const int k=kind[a],h=host[a];
            if((k!=0&&k!=1)||h<0||std::size_t(h)>=(k==0?cellTotal:faceTotal))throw std::invalid_argument("HEX charge kind or host index out of range");
            const std::size_t g=k==0?std::size_t(h):cellTotal+std::size_t(h);
            const bool rational=typed&&hostTypes[g]==radia_hdiv_typed::pyramidHost&&expo[3*a]==1&&expo[3*a+1]==1&&expo[3*a+2]==-1;
            for(int c=0;c<3;++c){if((expo[3*a+c]<0&&!rational)||expo[3*a+c]>2)throw std::invalid_argument("HEX charge exponent outside BDM1/BDM2 support");order=std::max(order,expo[3*a+c]);}
            if(k==1&&expo[3*a+2]!=0)throw std::invalid_argument("HEX face charges carry two reference exponents");}
        // Per-host counts are bounded by the tensor monomials of the order: BDM1 Duffy blocks hold at most 8 x 8.
        HostVector<int> first{HostFaultAllocator<int>("hex.validate-first")},count{HostFaultAllocator<int>("hex.validate-count")},global{HostFaultAllocator<int>("hex.validate-global")};
        HexPrepared::layout(*this,first,count,global,order);
        // BDM1 and every mixed mesh have the graded near family, whose outer and fine inner rules it requires.
        for(const auto* rule:{&ruleNear,&ruleInSelf}){const auto& w=rule==&ruleNear?ruleNearW:ruleInSelfW;
            if(order==2&&!typed?(!rule->empty()||!w.empty()):(rule->empty()||rule->size()>std::size_t(hexRuleCap)||w.size()!=rule->size()))
                throw std::invalid_argument("HEX near rules take 1..16 Gauss points for BDM1 and mixed meshes, none for pure BDM2");
            for(std::size_t k=0;k<rule->size();++k)if(!std::isfinite((*rule)[k])||!std::isfinite(w[k])||!((*rule)[k]>0)||!((*rule)[k]<1)||!(w[k]>0))
                throw std::invalid_argument("HEX rules require interior [0,1] points and positive weights");}
        // A mixed mesh may take a plain outer rule on its cell targets and the far rule beyond the switch radius; a pure hex mesh takes neither.
        if(!typed&&(!ruleNearCell.empty()||innerSwitch!=0.0))throw std::invalid_argument("HEX plain near rule and inner switch belong to mixed meshes");
        if(!std::isfinite(innerSwitch)||innerSwitch<0)throw std::invalid_argument("HEX inner switch must be finite and not negative");
        if(!typed&&!ruleTangent.empty())throw std::invalid_argument("HEX tangent rule belongs to mixed meshes");
        if(ruleTangent.size()>std::size_t(hexRuleCap)||ruleTangentW.size()!=ruleTangent.size())throw std::invalid_argument("HEX tangent rule takes 0..16 Gauss points");
        for(std::size_t k=0;k<ruleTangent.size();++k)if(!std::isfinite(ruleTangent[k])||!std::isfinite(ruleTangentW[k])||!(ruleTangent[k]>0)||!(ruleTangent[k]<1)||!(ruleTangentW[k]>0))throw std::invalid_argument("HEX rules require interior [0,1] points and positive weights");
        if(ruleNearCell.size()>std::size_t(hexRuleCap)||ruleNearCellW.size()!=ruleNearCell.size())throw std::invalid_argument("HEX plain near rule takes 0..16 Gauss points");
        for(std::size_t k=0;k<ruleNearCell.size();++k)if(!std::isfinite(ruleNearCell[k])||!std::isfinite(ruleNearCellW[k])||!(ruleNearCell[k]>0)||!(ruleNearCell[k]<1)||!(ruleNearCellW[k]>0))
            throw std::invalid_argument("HEX rules require interior [0,1] points and positive weights");
        // A far level has fewer points than the outer rule and starts further out than the level before it.
        {double previous=0.0;std::size_t previousPoints=ruleOut.size();bool ended=false;
            for(int k=0;k<hexFarLevels;++k){const auto& x=ruleFar[k];const auto& w=ruleFarW[k];
                if(x.empty()){if(!w.empty()||farRatio[k]!=0.0)throw std::invalid_argument("HEX far level has a ratio but no rule");ended=true;continue;}
                if(!typed||ended)throw std::invalid_argument("HEX far levels belong to mixed meshes and fill their slots in order");
                if(w.size()!=x.size()||x.size()>=previousPoints||!std::isfinite(farRatio[k])||!(farRatio[k]>previous))throw std::invalid_argument("HEX far levels need fewer points and a larger ratio each");
                for(std::size_t q=0;q<x.size();++q)if(!std::isfinite(x[q])||!std::isfinite(w[q])||!(x[q]>0)||!(x[q]<1)||!(w[q]>0))throw std::invalid_argument("HEX rules require interior [0,1] points and positive weights");
                previous=farRatio[k];previousPoints=x.size();}}
        const int monomials=(order+1)*(order+1);
        for(std::size_t g=0;g<count.size();++g)if(count[g]>(g<cellTotal?monomials*(order+1):monomials))
            throw std::invalid_argument("HEX host carries more charges than its tensor monomials");
        // CPU diagnostic knobs that change the HEX dispatch have no device route.
        for(const char* knob:{"RADIA_HDIV_HEX_PAIR_DUFFY","RADIA_HDIV_HEX_DISTORTED_FAR_FACTOR","RADIA_HDIV_HEX_MAX_ANISOTROPY",
                              "RADIA_HDIV_HEX_FAR_ONESIDED"}){const char* value=std::getenv(knob);
            if(value&&value[0]!='\0')throw std::invalid_argument(std::string(knob)+" has no device HEX Gram route");}
    }
};
// Physical-point monomial through the host reference coordinates (CPU EvalMono).
__device__ inline double flatMonomial(const FlatCharge& q,const double p[3]){
    using namespace radia_hdiv_p1_diagonal;
    if(q.kind==0){
        double reference[3];
        affineTetReference(q.vertices,q.inverse,p,reference);
        return tetReferenceMonomial(reference,q.expo);
    }
    return affineTriangleMonomial(q.vertices,q.inverse,p,q.expo);
}
// Exact INT_host m(y)/|p-y| dy for cell degree <= 1 and face degree <= 2 (CPU PhiAtHO_Analytic).
__device__ inline double flatInnerPotential(const FlatCharge& q,const double p[3]){
    return radia_hdiv_p1_diagonal::affinePolynomialPotential(
        q.kind == 0, q.degree, q.vertices, q.polyCenter, q.a, q.b, q.c, p);
}
struct FlatDevice {
    const FlatCharge* charges;const double* points;const double* weights;const double* lowPoints;const double* lowWeights;
    std::size_t n,stride,lowStride;const int* outerCount;const int* lowCount;double farFactor;
    // Per-charge graded-rule source and per-host flags: nonzero when a host
    // carries any charge outside affine P1 (cell constant, face degree <= 1).
    const radia_hdiv_python::P1ChargeSource* p1;const int* cellNonP1;const int* faceNonP1;
    // Curved P2 hosts: node tables and the touching Duffy rule.
    bool curved;const double* cellNodes;const double* faceNodes;const double* gl;const double* gw;int nq;
    bool hex;HexDevice hexd;
    // Mirror and cyclic images of the TET families; the HEX family holds its own in hexd.
    const HexImage* images;int imageCount;
    bool fp32Pairs;
    unsigned long long* pairCounts;
};
__device__ inline double flatQuadDot(const FlatDevice& d,std::size_t target,std::size_t source,bool fp32=false){
    const auto* P=d.points+3*d.stride*target;const auto* W=d.weights+d.stride*target;double sum=0.0;
    if(fp32)for(int k=0;k<d.outerCount[target];++k)
        sum+=float(W[k])*float(flatInnerPotential(d.charges[source],P+3*k));
    else for(int k=0;k<d.outerCount[target];++k)sum+=W[k]*flatInnerPotential(d.charges[source],P+3*k);
    return sum*0.07957747154594766788;
}
template<class Product=double,class TargetPoint>
__device__ inline double flatRuleProduct(const double* targetWeights, const double* sourcePoints,
    const double* sourceWeights, int targetCount, int sourceCount, TargetPoint targetPoint){
    return radia_hdiv_p1_diagonal::weightedLaplaceProduct<Product>(
        targetCount, sourceCount, targetWeights, targetPoint,
        [&](std::size_t j){return sourcePoints+3*j;},
        [&](std::size_t j){return sourceWeights[j];}) * 0.07957747154594766788;
}
__device__ inline double flatQuadDotFar(const FlatDevice& d,std::size_t target,std::size_t source){
    const auto* Px=d.lowPoints+3*d.lowStride*target;
    return flatRuleProduct(d.lowWeights+d.lowStride*target,d.lowPoints+3*d.lowStride*source,
        d.lowWeights+d.lowStride*source,d.lowCount[target],d.lowCount[source],
        [&](std::size_t i,double* x){for(int k=0;k<3;++k)x[k]=Px[3*i+k];});
}
// CPU P1TouchHosts for direct pairs: both hosts carry only affine P1 charges
// and share a vertex with bitwise-equal coordinates (self pairs included).
__device__ inline bool flatP1Touch(const FlatDevice& d,const FlatCharge& a,const FlatCharge& b){
    if((a.kind==0?d.cellNonP1:d.faceNonP1)[a.host]||(b.kind==0?d.cellNonP1:d.faceNonP1)[b.host])return false;
    return radia_hdiv_p1_diagonal::exactCornerTouch(a.vertices, a.kind ? 3 : 4, b.vertices, b.kind ? 3 : 4);
}
// CPU CurvedHostsTouch: two shared mesh vertices, or one when a face is involved.
__device__ inline bool curvedHostsTouch(const FlatCharge& a,const FlatCharge& b){
    return radia_hdiv_p1_diagonal::curvedCornerTouch(a.numbers, a.kind ? 3 : 4, b.numbers, b.kind ? 3 : 4);
}
// Target outer rule against the singularity-resolving curved Duffy potential of the source host.
__device__ inline double curvedDuffyDot(const FlatDevice& d,std::size_t target,std::size_t source,bool fp32=false){
    const auto& s=d.charges[source];const auto* P=d.points+3*d.stride*target;const auto* W=d.weights+d.stride*target;double sum=0.0;
    const double* nodes=s.kind?d.faceNodes+18*std::size_t(s.host):d.cellNodes+30*std::size_t(s.host);
    for(int k=0;k<d.outerCount[target];++k){const double* p=P+3*k;
        const double inner=s.kind?rad_hdiv_cuda::CurvedTriPotential(reinterpret_cast<const double(*)[3]>(nodes),s.expo[0],s.expo[1],p,d.gl,d.gw,d.nq,true)
            :rad_hdiv_cuda::CurvedTetPotential(reinterpret_cast<const double(*)[3]>(nodes),s.expo[0],s.expo[1],s.expo[2],p,d.gl,d.gw,d.nq,true);
        if(fp32)sum+=float(W[k])*float(inner);else sum+=W[k]*inner;}
    return sum*0.07957747154594766788;
}
// CPU QuadBlockHOCurvedDirect: high outer rule of both hosts, target-major sums.
template<class Product=double> __device__ inline double curvedDirectDot(const FlatDevice& d,std::size_t target,std::size_t source){
    const auto* Px=d.points+3*d.stride*target;
    return flatRuleProduct<Product>(d.weights+d.stride*target,d.points+3*d.stride*source,
        d.weights+d.stride*source,d.outerCount[target],d.outerCount[source],
        [&](std::size_t i,double* x){for(int k=0;k<3;++k)x[k]=Px[3*i+k];});
}
__device__ inline double flatDirectEntry(const FlatDevice& d,std::size_t a,std::size_t b,bool fp32=false){
    const auto& qa=d.charges[a];const auto& qb=d.charges[b];
    if(a!=b&&d.farFactor<1e29){
        const double dx=qa.center[0]-qb.center[0],dy=qa.center[1]-qb.center[1],dz=qa.center[2]-qb.center[2];
        if(sqrt(dx*dx+dy*dy+dz*dz)>d.farFactor*(qa.size+qb.size))
            return 0.5*(flatQuadDotFar(d,a,b)+flatQuadDotFar(d,b,a));
    }
    if(d.curved){
        if(curvedHostsTouch(qa,qb))return a==b?curvedDuffyDot(d,a,a,fp32):0.5*(curvedDuffyDot(d,a,b,fp32)+curvedDuffyDot(d,b,a,fp32));
        return fp32?curvedDirectDot<float>(d,a,b):curvedDirectDot(d,a,b);
    }
    if(flatP1Touch(d,qa,qb))
        return fp32?radia_hdiv_p1_diagonal::pairEntry<24,16,float>(d.p1[a],d.p1[b]):
            radia_hdiv_p1_diagonal::pairEntry(d.p1[a],d.p1[b]);
    if(a==b)return flatQuadDot(d,a,a,fp32);
    return 0.5*(flatQuadDot(d,a,b,fp32)+flatQuadDot(d,b,a,fp32));
}
// The image of a pair: by the isometry only the target's points move by T^-1 and the source keeps its monomial-folded
// rule. CPU QuadDotFarImage.
__device__ inline double flatQuadDotFarImage(const FlatDevice& d,std::size_t target,std::size_t source,const HexImage& m){
    const auto* Px=d.lowPoints+3*d.lowStride*target;
    return flatRuleProduct(d.lowWeights+d.lowStride*target,d.lowPoints+3*d.lowStride*source,
        d.lowWeights+d.lowStride*source,d.lowCount[target],d.lowCount[source],
        [&](std::size_t i,double* x){hexImagePoint(m,Px+3*i,x);});
}
// CPU ImageFarPair: the direct far rule on the image geometry, self pairs included.
__device__ inline bool flatImageFar(const FlatDevice& d,const FlatCharge& a,const FlatCharge& b,const HexImage& m){
    if(d.farFactor>=1e29)return false;
    double c[3];hexImagePoint(m,a.center,c);
    const double dx=c[0]-b.center[0],dy=c[1]-b.center[1],dz=c[2]-b.center[2];
    return sqrt(dx*dx+dy*dy+dz*dz)>d.farFactor*(a.size+b.size);
}
// CPU P1TouchHosts with an image: graded when a mapped source vertex lies within the gap bound of a target vertex.
__device__ inline int flatP1TouchImage(const FlatDevice& d,const FlatCharge& t,const FlatCharge& s,const HexImage& m){
    if((t.kind==0?d.cellNonP1:d.faceNonP1)[t.host]||(s.kind==0?d.cellNonP1:d.faceNonP1)[s.host])return 0;
    const double gap = radia_hdiv_p1_diagonal::p1ImageGapFraction * (t.size + s.size);
    return radia_hdiv_p1_diagonal::mappedCornerTouch<false>(
        t.vertices, t.kind ? 3 : 4, s.vertices, s.kind ? 3 : 4, gap, 1,
        [&](const double* in, double* out) { hexImageVector(m, in, out); });
}
// CPU QuadDotRefl: the graded entry of the target vertices mapped by T^-1, else the analytic potential at its mapped rule.
__device__ inline double flatDirectedImage(const FlatDevice& d,std::size_t target,std::size_t source,const HexImage& m){
    const auto& t=d.charges[target];
    if(flatP1TouchImage(d,t,d.charges[source],m)){double mapped[12];for(int i=0;i<(t.kind?3:4);++i)hexImagePoint(m,t.vertices+3*i,mapped+3*i);
        radia_hdiv_python::P1ChargeSource moved;
        if(!radia_hdiv_python::p1ChargeSourceInto(t.kind,mapped,t.expo,moved))return NAN;
        return radia_hdiv_p1_diagonal::pairEntry(moved,d.p1[source]);}
    const auto* P=d.points+3*d.stride*target;const auto* W=d.weights+d.stride*target;double sum=0.0;
    for(int k=0;k<d.outerCount[target];++k){double p[3];hexImagePoint(m,P+3*k,p);sum+=W[k]*flatInnerPotential(d.charges[source],p);}
    return sum*0.07957747154594766788;
}
// CPU ImageHostsTouch: two mapped corners coincide, or one when a face is involved.
__device__ inline bool curvedImageTouch(const FlatCharge& t,const FlatCharge& s,const HexImage& m){
    const double tol = radia_hdiv_p1_diagonal::curvedImageGapFraction * (t.size + s.size);
    return radia_hdiv_p1_diagonal::mappedCornerTouch<true>(
        t.vertices, t.kind ? 3 : 4, s.vertices, s.kind ? 3 : 4, tol, t.kind || s.kind ? 1 : 2,
        [&](const double* in, double* out) { hexImageVector(m, in, out); });
}
// CPU QuadBlockHOTetImage on curved hosts: the Duffy potential of the source at the target's mapped points when the
// image touches, else the high tensor product.
__device__ inline double curvedDirectedImage(const FlatDevice& d,std::size_t target,std::size_t source,const HexImage& m,bool touch){
    const auto& s=d.charges[source];const auto* P=d.points+3*d.stride*target;const auto* W=d.weights+d.stride*target;double sum=0.0;
    if(touch){const double* nodes=s.kind?d.faceNodes+18*std::size_t(s.host):d.cellNodes+30*std::size_t(s.host);
        for(int k=0;k<d.outerCount[target];++k){double p[3];hexImagePoint(m,P+3*k,p);
            const double inner=s.kind?rad_hdiv_cuda::CurvedTriPotential(reinterpret_cast<const double(*)[3]>(nodes),s.expo[0],s.expo[1],p,d.gl,d.gw,d.nq,true)
                :rad_hdiv_cuda::CurvedTetPotential(reinterpret_cast<const double(*)[3]>(nodes),s.expo[0],s.expo[1],s.expo[2],p,d.gl,d.gw,d.nq,true);
            sum+=W[k]*inner;}
        return sum*0.07957747154594766788;}
    return flatRuleProduct(W,d.points+3*d.stride*source,d.weights+d.stride*source,
        d.outerCount[target],d.outerCount[source],
        [&](std::size_t i,double* p){hexImagePoint(m,P+3*i,p);});
}
// One direction of one image term under the rule already chosen for its own distance.
__device__ inline double flatDirectedTerm(const FlatDevice& d, std::size_t target, std::size_t source, const HexImage& image,
                                          bool useLow, bool touch){
    if (useLow) return flatQuadDotFarImage(d, target, source, image);
    return d.curved ? curvedDirectedImage(d, target, source, image, touch) : flatDirectedImage(d, target, source, image);
}
// Each direction of a rotated pair is one pair of the full ring and takes the rule of its own distance, as on the CPU:
// across the seam one direction can be far while the other is near. A mirror has equal distances.
__device__ inline double flatImageTerm(const FlatDevice& d, std::size_t a, std::size_t b, const HexImage& image){
    const auto& target = d.charges[a];
    const auto& source = d.charges[b];
    const bool mirror = image.rotated == 0.0;
    const bool farAb = flatImageFar(d, target, source, image);
    const bool farBa = a == b || mirror ? farAb : flatImageFar(d, source, target, image);
    const bool touch = d.curved && !farAb && curvedImageTouch(target, source, image);
    const double ab = flatDirectedTerm(d, a, b, image, farAb, touch);
    // A curved mirror pair apart from its image is an exact transpose and needs one direction.
    if (a == b || (d.curved && mirror && !farAb && !touch)) return ab;
    return 0.5 * (ab + flatDirectedTerm(d, b, a, image, farBa, d.curved && !farBa && curvedImageTouch(source, target, image)));
}
__device__ inline void flatCanonicalPair(const FlatDevice& d, std::size_t& a, std::size_t& b){
    const auto& target = d.charges[a];
    const auto& source = d.charges[b];
    if (source.kind < target.kind || (source.kind == target.kind &&
        (source.host < target.host || (source.host == target.host && b < a)))) {
        const auto swap = a;
        a = b;
        b = swap;
    }
}
__device__ inline bool flatFaceFixedByMirror(const FlatDevice& d, std::size_t index, int mask)
{
    const auto& charge = d.charges[index];
    if (charge.kind != 1)
        return false;
    const double* nodes = d.curved ? d.faceNodes + 18 * std::size_t(charge.host) : charge.vertices;
    return radia_hdiv_p1_diagonal::NodesFixedByReflection(mask, nodes, d.curved ? 6 : 3);
}
// An odd reflection cancels a fixed face exactly, including pairs on the far queue.
__device__ inline bool flatOddMirrorZero(const FlatDevice& d,std::size_t a,std::size_t b){
    if(d.imageCount!=1||d.images[0].sign!=-1.0||d.images[0].rotated)return false;
    const auto& m=d.images[0];
    const int mask=(m.flip[0]<0.0?1:0)|(m.flip[1]<0.0?2:0)|(m.flip[2]<0.0?4:0);
    return flatFaceFixedByMirror(d,a,mask)||flatFaceFixedByMirror(d,b,mask);
}
// Integrate the common affine basis once per source host and target point.
// Use the same scalar kernels as the single-charge rule, in local coordinates.
constexpr int flatMomentCount = 1 + 3 + 9;
__device__ inline void flatAffineMoments(const FlatCharge& q, int degree, const double* point, double* out)
{
    using rad_hdiv_cuda::PhiTet;
    using rad_hdiv_cuda::TriPotential;
    using rad_hdiv_cuda::TetMoment1;
    using rad_hdiv_cuda::TriMoment1;
    using rad_hdiv_cuda::TriMoment2;
    double x[3], v[4][3];
    for (int k = 0; k < 3; ++k) {
        x[k] = point[k] - q.polyCenter[k];
        for (int i = 0; i < (q.kind ? 3 : 4); ++i)
            v[i][k] = q.vertices[3*i+k] - q.polyCenter[k];
    }
    out[0] = q.kind ? TriPotential(v, x) : PhiTet(v, x);
    if (!degree) return;
    double first[3];
    if (q.kind) TriMoment1(v, x, first);
    else TetMoment1(v, x, first);
    for (int k = 0; k < 3; ++k) out[1+k] = first[k];
    if (degree < 2) return;
    // Only a triangular face can have quadratic densities.
    double second[3][3];
    TriMoment2(v, x, second);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) out[4+3*i+j] = second[i][j];
}

__device__ inline double flatMomentPotential(const FlatCharge& q, const double* moment)
{
    double value = q.a * moment[0];
    if (q.degree >= 1)
        for (int i = 0; i < 3; ++i) value += q.b[i] * moment[1+i];
    if (q.degree >= 2)
        for (int i = 0; i < 9; ++i) value += q.c[i] * moment[4+i];
    return value;
}

// Charges of one host as a run of the permuted order, and the block of two runs: every charge of a host shares its points,
// and one evaluation of the host's moments serves all of its densities. The rules are those of flatEntry, host by host.
constexpr int flatHostCharges=6;  // BDM2: 4 per cell, 6 per face
struct FlatRun {const std::size_t* charge;int count;};
enum FlatRule:int {flatLow,flatHigh,flatPotential,flatCurvedTouch};
// FP32 closed forms of BDM2 hosts cancel too much. Pairs whose bounding spheres are apart take the high rules on both hosts
// instead, which have nothing to cancel; the closer ones evaluate the closed form in FP64. The P1 rules are too coarse for
// the tensor product, so P1 retains analytic moments with FP32 outer products.
__device__ inline bool flatHighModes(const FlatDevice& d,const FlatCharge& a,const FlatCharge& b){
    return !d.curved&&(a.kind==0?d.cellNonP1:d.faceNonP1)[a.host]&&(b.kind==0?d.cellNonP1:d.faceNonP1)[b.host];
}
// One direction: the rule of the target against the source, scaled and added to out[target][source] or its transpose.
// Opposite sectors can cancel almost completely. Split both operands so that
// each quadrature product stays FP32 while its first-order errors enter the FP64 sum.
__device__ inline double flatSectorProduct(double weight,double inverse){
    const float w=float(weight),r=float(inverse),p=w*r;
    return double(p)+double(fmaf(w,r,-p))+double(float(weight-w)*r)+double(w*float(inverse-r));
}
// Closed forms lose digits by cancellation, especially on rotated sectors. Evaluate them in FP64.
// Real selects the quadrature products. Every sum is FP64.
template<class Real> __device__ inline void flatDirectedBlock(const FlatDevice& d,FlatRun t,FlatRun s,const HexImage* image,FlatRule rule,double factor,bool transposed,double* out,int stride){
    const auto first=t.charge[0],source=s.charge[0];const auto& q=d.charges[source];
    const std::size_t width=rule==flatLow?d.lowStride:d.stride;
    const double* P=(rule==flatLow?d.lowPoints:d.points)+3*width*first;const double* W=rule==flatLow?d.lowWeights:d.weights;
    const int points=(rule==flatLow?d.lowCount:d.outerCount)[first];
    bool compensate=false;
    if(sizeof(Real)==sizeof(float)&&rule<=flatHigh&&d.imageCount&&flatHighModes(d,d.charges[first],q)){
        for(int i=0;i<d.imageCount;++i)if(d.images[i].rotated){compensate=true;break;}
    }
    constexpr int moments=flatMomentCount;
    double sum[flatHostCharges*moments]={};int degree=0,columns=s.count;
    if(rule==flatPotential){for(int l=0;l<s.count;++l)degree=max(degree,d.charges[s.charge[l]].degree);columns=degree==0?1:degree==1?4:moments;}
    const double* Y=P;const int sourcePoints=rule<=flatHigh?(rule==flatLow?d.lowCount:d.outerCount)[source]:0;
    if(rule<=flatHigh)Y=(rule==flatLow?d.lowPoints:d.points)+3*width*source;
    for(int k=0;k<points;++k){double x[3]={P[3*k],P[3*k+1],P[3*k+2]},inner[moments]={};
        if(image)hexImagePoint(*image,P+3*k,x);
        if(rule==flatPotential)flatAffineMoments(q,degree,x,inner);
        else if(rule==flatCurvedTouch){const auto exponent=[&](int i,int c){return d.charges[s.charge[i]].expo[c];};
            if(q.kind)rad_hdiv_cuda::CurvedTriPotentialMoments(reinterpret_cast<const double(*)[3]>(d.faceNodes+18*std::size_t(q.host)),x,d.gl,d.gw,d.nq,true,s.count,exponent,inner);
            else rad_hdiv_cuda::CurvedTetPotentialMoments(reinterpret_cast<const double(*)[3]>(d.cellNodes+30*std::size_t(q.host)),x,d.gl,d.gw,d.nq,true,s.count,exponent,inner);}
        else for(int j=0;j<sourcePoints;++j){
            const double dx=x[0]-Y[3*j],dy=x[1]-Y[3*j+1],dz=x[2]-Y[3*j+2];
            if(compensate){
                const double norm2=dx*dx+dy*dy+dz*dz;
                if(!(norm2>0.0))continue;
                const double inverse=1.0/sqrt(norm2);
                for(int l=0;l<s.count;++l)inner[l]+=flatSectorProduct(W[width*s.charge[l]+j],inverse);
                continue;
            }
            const Real X=Real(dx),Z=Real(dy),U=Real(dz),square=X*X+Z*Z+U*U;if(!(square>Real(0)))continue;
            const Real inverse=Real(1)/sqrt(square);for(int l=0;l<s.count;++l)inner[l]+=Real(W[width*s.charge[l]+j])*inverse;}
        for(int i=0;i<t.count;++i){const double w=W[width*t.charge[i]+k];for(int c=0;c<columns;++c)sum[i*columns+c]+=
            rule==flatPotential ? Real(w)*Real(inner[c]) : w*inner[c];}
    }
    factor*=0.07957747154594766788;
    for(int i=0;i<t.count;++i)for(int l=0;l<s.count;++l){const auto& c=d.charges[s.charge[l]];
        const double value=rule==flatPotential?flatMomentPotential(c,sum+i*columns):sum[i*columns+l];
        out[transposed?l*stride+i:i*stride+l]+=factor*value;}
}
__device__ inline bool flatApart(const FlatCharge& a,const FlatCharge& b,const HexImage* m,double factor){
    double c[3]={a.center[0],a.center[1],a.center[2]};if(m)hexImagePoint(*m,a.center,c);
    const double dx=c[0]-b.center[0],dy=c[1]-b.center[1],dz=c[2]-b.center[2];
    return sqrt(dx*dx+dy*dy+dz*dz)>factor*(a.size+b.size);
}
// Whether the direct term of a pair on the FP32 route has an FP32 integrand.
__device__ inline bool flatDirectFp32(const FlatDevice& d,const FlatCharge& a,const FlatCharge& b){
    if(d.farFactor<1e29&&flatApart(a,b,nullptr,d.farFactor))return true;
    return d.curved?!curvedHostsTouch(a,b):!flatHighModes(d,a,b)||flatApart(a,b,nullptr,1.0);
}
// out: t.count rows of s.count. Returns true when the direct term takes the graded P1 rule and the caller has to add it.
template<class Real> __device__ inline bool flatHostBlock(const FlatDevice& d,FlatRun t,FlatRun s,double* out){
    const auto& a=d.charges[t.charge[0]];const auto& b=d.charges[s.charge[0]];const int stride=s.count;
    bool graded=false;for(int e=0;e<t.count*stride;++e)out[e]=0.0;
    if(flatOddMirrorZero(d,t.charge[0],s.charge[0]))return false;
    const bool split=sizeof(Real)==sizeof(float)&&flatHighModes(d,a,b);
    const auto one=[&](FlatRun x,FlatRun y,const HexImage* image,FlatRule rule,double factor,bool transposed){
        if(split&&rule==flatPotential)flatDirectedBlock<double>(d,x,y,image,rule,factor,transposed,out,stride);
        else flatDirectedBlock<Real>(d,x,y,image,rule,factor,transposed,out,stride);};
    const auto both=[&](const HexImage* image,FlatRule ab,FlatRule ba,double factor){one(t,s,image,ab,0.5*factor,false);one(s,t,image,ba,0.5*factor,true);};
    const double dx=a.center[0]-b.center[0],dy=a.center[1]-b.center[1],dz=a.center[2]-b.center[2];
    if(d.farFactor<1e29&&sqrt(dx*dx+dy*dy+dz*dz)>d.farFactor*(a.size+b.size))flatDirectedBlock<Real>(d,t,s,nullptr,flatLow,1.0,false,out,stride);
    else if(d.curved){if(curvedHostsTouch(a,b))both(nullptr,flatCurvedTouch,flatCurvedTouch,1.0);else flatDirectedBlock<Real>(d,t,s,nullptr,flatHigh,1.0,false,out,stride);}
    else if(flatP1Touch(d,a,b))graded=true;
    else if(split&&flatApart(a,b,nullptr,1.0))one(t,s,nullptr,flatHigh,1.0,false);
    else both(nullptr,flatPotential,flatPotential,1.0);
    for(int k=0;k<d.imageCount;++k){const auto& m=d.images[k];const bool mirror=m.rotated==0.0;
        const bool farAb=flatImageFar(d,a,b,m),farBa=mirror?farAb:flatImageFar(d,b,a,m);
        if(!d.curved&&((!farAb&&flatP1TouchImage(d,a,b,m))||(!farBa&&flatP1TouchImage(d,b,a,m)))){
            for(int i=0;i<t.count;++i)for(int l=0;l<stride;++l){std::size_t x=t.charge[i],y=s.charge[l];flatCanonicalPair(d,x,y);out[i*stride+l]+=m.sign*flatImageTerm(d,x,y,m);}
            continue;}
        const bool touchAb=d.curved&&!farAb&&curvedImageTouch(a,b,m);
        const bool apartAb=split&&flatApart(a,b,&m,1.0),apartBa=split&&(mirror?apartAb:flatApart(b,a,&m,1.0));
        const auto rule=[&](bool useLow,bool touch,bool apart){return useLow?flatLow:d.curved?(touch?flatCurvedTouch:flatHigh):apart?flatHigh:flatPotential;};
        if(mirror&&(farAb||apartAb||(d.curved&&!touchAb)))flatDirectedBlock<Real>(d,t,s,&m,farAb?flatLow:flatHigh,m.sign,false,out,stride);
        else both(&m,rule(farAb,touchAb,apartAb),rule(farBa,d.curved&&!farBa&&curvedImageTouch(b,a,m),apartBa),m.sign);
    }
    return graded;
}
// Every term of the pair takes the low rule.
__device__ inline bool flatHostsFar(const FlatDevice& d,const FlatCharge& a,const FlatCharge& b){
    const double dx=a.center[0]-b.center[0],dy=a.center[1]-b.center[1],dz=a.center[2]-b.center[2];
    if(!(d.farFactor<1e29&&sqrt(dx*dx+dy*dy+dz*dz)>d.farFactor*(a.size+b.size)))return false;
    for(int k=0;k<d.imageCount;++k)if(!flatImageFar(d,a,b,d.images[k])||!flatImageFar(d,b,a,d.images[k]))return false;
    return true;
}
__device__ inline double flatEntry(const FlatDevice& d,std::size_t a,std::size_t b,bool fp32=false){
    if(d.hex){
        if(fp32&&d.pairCounts){
            const auto& h=d.hexd;const int t=h.chargeHost[a],s=h.chargeHost[b];
            HexAdjacency adjacency;
            const bool useFloat=hexTetNearProducts(h,t,s,0,hexClassify(h,t,s,adjacency));
            atomicAdd(d.pairCounts+(useFloat?0:1),1ULL);
        }
        return hexEntry(d.hexd,a,b);
    }
    if (d.imageCount == 1 && d.images[0].sign == -1.0 && !d.images[0].rotated) {
        const auto& image = d.images[0];
        const int mask = (image.flip[0] < 0.0 ? 1 : 0) |
                         (image.flip[1] < 0.0 ? 2 : 0) |
                         (image.flip[2] < 0.0 ? 4 : 0);
        if (flatFaceFixedByMirror(d, a, mask) || flatFaceFixedByMirror(d, b, mask))
            return 0.0;
    }
    flatCanonicalPair(d,a,b);
    if(fp32&&d.pairCounts){
        const auto& qa=d.charges[a];const auto& qb=d.charges[b];
        const double dx=qa.center[0]-qb.center[0],dy=qa.center[1]-qb.center[1],dz=qa.center[2]-qb.center[2];
        if(a==b||d.farFactor>=1e29||sqrt(dx*dx+dy*dy+dz*dz)<=d.farFactor*(qa.size+qb.size))
            atomicAdd(d.pairCounts,1ULL);
    }
    double value=flatDirectEntry(d,a,b,fp32);
    for(int i=0;i<d.imageCount;++i)value+=d.images[i].sign*flatImageTerm(d,a,b,d.images[i]);
    return value;
}
// One thread per charge: host maps, monomial-folded outer/low rules and the
// A + B.y + y^T C y physical expansion (CPU constructor + InitHOPolynomialCoefficients).
__global__ void prepareFlatCharges(std::size_t n,const double* cells,std::size_t cellCount,const double* faces,std::size_t faceCount,
        const int* hosts,const int* kinds,const int* exponents,
        const FlatRulePoint* tet,int nt,const FlatRulePoint* tri,int nr,const FlatRulePoint* tetLow,int ntl,const FlatRulePoint* triLow,int nrl,
        std::size_t stride,std::size_t lowStride,FlatCharge* charges,double* points,double* weights,int* outerCount,
        double* lowPoints,double* lowWeights,int* lowCount,radia_hdiv_python::P1ChargeSource* p1,
        int* cellNonP1,int* faceNonP1,int* invalid){
    const auto a=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(a>=n)return;
    FlatCharge q{};q.kind=kinds[a];q.host=hosts[a];
    for(int k=0;k<3;++k)q.expo[k]=exponents[3*a+k];
    if((q.kind!=0&&q.kind!=1)||q.host<0||q.expo[0]<0||q.expo[1]<0||q.expo[2]<0||
       (q.kind==0&&std::size_t(q.host)>=cellCount)||(q.kind==1&&(std::size_t(q.host)>=faceCount||q.expo[2]!=0))){atomicExch(invalid,1);return;}
    // BDM1/BDM2: cell degree <= 1, face degree <= 2. Higher modes need the Duffy/ladder kernels.
    // Bound each component before summing; this backstops FlatBlock::validate.
    const int limit=q.kind==0?1:2;
    if(q.expo[0]>limit||q.expo[1]>limit||q.expo[2]>limit){atomicExch(invalid,2);return;}
    q.degree=q.expo[0]+q.expo[1]+q.expo[2];
    if(q.degree>limit){atomicExch(invalid,2);return;}
    const int vertexCount=q.kind==0?4:3;const double* V=q.kind==0?cells+12*std::size_t(q.host):faces+9*std::size_t(q.host);
    for(int i=0;i<3*vertexCount;++i)q.vertices[i]=V[i];
    double measure,beta[3][3]={};int coordinates;
    if(q.kind==0){
        double E[9];for(int r=0;r<3;++r)for(int col=0;col<3;++col)E[r*3+col]=V[3*(col+1)+r]-V[r];
        const double det=E[0]*(E[4]*E[8]-E[5]*E[7])-E[1]*(E[3]*E[8]-E[5]*E[6])+E[2]*(E[3]*E[7]-E[4]*E[6]);
        const double iv=1.0/det;double* I=q.inverse;
        I[0]=(E[4]*E[8]-E[5]*E[7])*iv;I[1]=-(E[1]*E[8]-E[2]*E[7])*iv;I[2]=(E[1]*E[5]-E[2]*E[4])*iv;
        I[3]=-(E[3]*E[8]-E[5]*E[6])*iv;I[4]=(E[0]*E[8]-E[2]*E[6])*iv;I[5]=-(E[0]*E[5]-E[2]*E[3])*iv;
        I[6]=(E[3]*E[7]-E[4]*E[6])*iv;I[7]=-(E[0]*E[7]-E[1]*E[6])*iv;I[8]=(E[0]*E[4]-E[1]*E[3])*iv;
        measure=fabs(det);
        for(int i=0;i<3;++i)for(int k=0;k<3;++k)beta[i][k]=I[3*i+k];coordinates=3;
    }else{
        double a1[3],a2[3];for(int k=0;k<3;++k){a1[k]=V[3+k]-V[k];a2[k]=V[6+k]-V[k];}
        const double a1a2=a1[0]*a2[0]+a1[1]*a2[1]+a1[2]*a2[2];
        const double g[4]={a1[0]*a1[0]+a1[1]*a1[1]+a1[2]*a1[2],a1a2,a1a2,a2[0]*a2[0]+a2[1]*a2[1]+a2[2]*a2[2]};
        const double iv=1.0/(g[0]*g[3]-g[1]*g[2]);double* G=q.inverse;
        G[0]=g[3]*iv;G[1]=-g[1]*iv;G[2]=-g[2]*iv;G[3]=g[0]*iv;
        const double cr[3]={a1[1]*a2[2]-a1[2]*a2[1],a1[2]*a2[0]-a1[0]*a2[2],a1[0]*a2[1]-a1[1]*a2[0]};
        measure=2.0*(0.5*sqrt(cr[0]*cr[0]+cr[1]*cr[1]+cr[2]*cr[2]));
        for(int k=0;k<3;++k){beta[0][k]=G[0]*a1[k]+G[1]*a2[k];beta[1][k]=G[2]*a1[k]+G[3]*a2[k];}coordinates=2;
    }
    if(!isfinite(measure)||!(measure>0)){atomicExch(invalid,1);return;}
    for(int i=0;i<9;++i)if(!isfinite(q.inverse[i])){atomicExch(invalid,1);return;}
    // Far/near centre and bounding radius; the polynomial centre sums before dividing.
    for(int i=0;i<vertexCount;++i)for(int k=0;k<3;++k)q.center[k]+=V[3*i+k]/double(vertexCount);
    for(int k=0;k<3;++k){for(int i=0;i<vertexCount;++i)q.polyCenter[k]+=V[3*i+k];q.polyCenter[k]/=vertexCount;}
    for(int i=0;i<vertexCount;++i){const double dx=V[3*i]-q.center[0],dy=V[3*i+1]-q.center[1],dz=V[3*i+2]-q.center[2];
        const double r=sqrt(dx*dx+dy*dy+dz*dz);if(r>q.size)q.size=r;}
    {
        double V0[3];for(int k=0;k<3;++k)V0[k]=V[k]-q.polyCenter[k];
        radia_hdiv_p1_diagonal::affinePolynomialCoefficients(
            coordinates,q.expo,beta,V0,q.a,q.b,q.c);
    }
    auto map=[&](const FlatRulePoint& r,double* P){
        if(q.kind==0)for(int k=0;k<3;++k)P[k]=V[k]+r.xi[0]*(V[3+k]-V[k])+r.xi[1]*(V[6+k]-V[k])+r.xi[2]*(V[9+k]-V[k]);
        else for(int k=0;k<3;++k)P[k]=V[k]+r.xi[0]*(V[3+k]-V[k])+r.xi[1]*(V[6+k]-V[k]);
    };
    const FlatRulePoint* outer=q.kind==0?tet:tri;const int no=q.kind==0?nt:nr;
    for(int k=0;k<no;++k){double* P=points+3*(stride*a+k);map(outer[k],P);
        weights[stride*a+k]=outer[k].weight*measure*flatMonomial(q,P);}
    outerCount[a]=no;
    const FlatRulePoint* low=q.kind==0?tetLow:triLow;const int nl=q.kind==0?ntl:nrl;
    for(int k=0;k<nl;++k){double* P=lowPoints+3*(lowStride*a+k);map(low[k],P);
        lowWeights[lowStride*a+k]=low[k].weight*measure*flatMonomial(q,P);}
    lowCount[a]=nl;
    // CPU P1TouchHosts eligibility, folded per host; the graded source uses the shared CPU frame.
    if(q.expo[2]!=0||q.expo[0]+q.expo[1]>(q.kind==1?1:0))atomicExch((q.kind==0?cellNonP1:faceNonP1)+q.host,1);
    else if(!radia_hdiv_python::p1ChargeSourceInto(q.kind,q.vertices,q.expo,p1[a])||!isfinite(p1[a].constant)||
            !isfinite(p1[a].gradient[0])||!isfinite(p1[a].gradient[1])||!isfinite(p1[a].gradient[2])){atomicExch(invalid,1);return;}
    charges[a]=q;
}
// One thread per curved charge (CPU curved high-order constructor): centre is
// the corner mean, size the P2-node bounding radius, and every rule point is
// mapped with weight (rule weight x curved measure) x reference monomial.
__global__ void prepareCurvedCharges(std::size_t n,const double* cellNodes,std::size_t cellCount,const double* faceNodes,std::size_t faceCount,
        const int* cellNumbers,const int* faceNumbers,const int* hosts,const int* kinds,const int* exponents,
        const FlatRulePoint* tet,int nt,const FlatRulePoint* tri,int nr,const FlatRulePoint* tetLow,int ntl,const FlatRulePoint* triLow,int nrl,
        std::size_t stride,std::size_t lowStride,FlatCharge* charges,double* points,double* weights,int* outerCount,
        double* lowPoints,double* lowWeights,int* lowCount,int* invalid){
    const auto a=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(a>=n)return;
    FlatCharge q{};q.kind=kinds[a];q.host=hosts[a];
    for(int k=0;k<3;++k)q.expo[k]=exponents[3*a+k];
    if((q.kind!=0&&q.kind!=1)||q.host<0||q.expo[0]<0||q.expo[1]<0||q.expo[2]<0||
       (q.kind==0&&std::size_t(q.host)>=cellCount)||(q.kind==1&&(std::size_t(q.host)>=faceCount||q.expo[2]!=0))){atomicExch(invalid,1);return;}
    const int limit=q.kind==0?1:2;
    if(q.expo[0]>limit||q.expo[1]>limit||q.expo[2]>limit){atomicExch(invalid,2);return;}
    q.degree=q.expo[0]+q.expo[1]+q.expo[2];
    if(q.degree>limit){atomicExch(invalid,2);return;}
    const int corners=q.kind==0?4:3,nodes=q.kind==0?10:6;
    const double* X=q.kind==0?cellNodes+30*std::size_t(q.host):faceNodes+18*std::size_t(q.host);
    const int* numbers=q.kind==0?cellNumbers+4*std::size_t(q.host):faceNumbers+3*std::size_t(q.host);
    for(int i=0;i<corners;++i){q.numbers[i]=numbers[i];for(int k=0;k<3;++k)q.vertices[3*i+k]=X[3*i+k];}
    for(int i=0;i<corners;++i)for(int k=0;k<3;++k)q.center[k]+=X[3*i+k]/double(corners);
    for(int i=0;i<nodes;++i){const double dx=X[3*i]-q.center[0],dy=X[3*i+1]-q.center[1],dz=X[3*i+2]-q.center[2];
        const double r=sqrt(dx*dx+dy*dy+dz*dz);if(r>q.size)q.size=r;}
    auto mapped=[&](const FlatRulePoint& r,double* P,double& w){double measure;
        if(q.kind==0)rad_hdiv_cuda::CurvedTetMapMeasure(reinterpret_cast<const double(*)[3]>(X),r.xi[0],r.xi[1],r.xi[2],P,measure);
        else rad_hdiv_cuda::CurvedTriMapMeasure(reinterpret_cast<const double(*)[3]>(X),r.xi[0],r.xi[1],P,measure);
        double mono=radia_hdiv_p1_diagonal::affineIntegerPower(r.xi[0],q.expo[0])*radia_hdiv_p1_diagonal::affineIntegerPower(r.xi[1],q.expo[1]);if(q.kind==0)mono*=radia_hdiv_p1_diagonal::affineIntegerPower(r.xi[2],q.expo[2]);
        if(!isfinite(measure)||!(measure>0))atomicExch(invalid,1);
        w=r.weight*measure*mono;};
    const FlatRulePoint* outer=q.kind==0?tet:tri;const int no=q.kind==0?nt:nr;
    for(int k=0;k<no;++k)mapped(outer[k],points+3*(stride*a+k),weights[stride*a+k]);
    outerCount[a]=no;
    const FlatRulePoint* low=q.kind==0?tetLow:triLow;const int nl=q.kind==0?ntl:nrl;
    for(int k=0;k<nl;++k)mapped(low[k],lowPoints+3*(lowStride*a+k),lowWeights[lowStride*a+k]);
    lowCount[a]=nl;
    charges[a]=q;
}
// CPU ComputeChargeSigma: an image of opposite sign cancels the self term of a charge on its plane. That charge
// keeps scale 1 (the similarity leaves its zero row at roundoff); every other diagonal must be positive.
__device__ inline bool flatChargeScale(const FlatDevice& d,std::size_t a,double diagonal,double& scale){
    if(!isfinite(diagonal))return false;
    const int images=d.hex?d.hexd.imageCount:d.imageCount;
    if(images>0){const double direct=d.hex?hexTermEntry(d.hexd,a,a,0):flatDirectEntry(d,a,a);
        if(isfinite(direct)&&direct>0.0&&fabs(diagonal)<=64.0*2.220446049250313e-16*(1.0+images)*fabs(direct)){scale=1.0;return true;}}
    if(!(diagonal>0.0))return false;
    scale=sqrt(diagonal);return true;
}
__global__ void flatPhysicalScale(FlatDevice d,const double* matrix,double* scale,int* invalid){
    const auto a=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(a>=d.n)return;
    double value=0.0;if(!flatChargeScale(d,a,matrix[a*d.n+a],value)){atomicExch(invalid,1);return;}scale[a]=value;
}
__global__ void assembleFlatGram(FlatDevice d,std::size_t first,std::size_t count,double* matrix,int* invalid){
    const auto i=first+std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=first+count)return;
    const auto row=i/d.n,col=i%d.n;if(row>col)return;
    const double value=flatEntry(d,row,col,d.fp32Pairs);
    if(!isfinite(value))atomicExch(invalid,1);
    matrix[row*d.n+col]=value;if(row!=col)matrix[col*d.n+row]=value;
}
// Prepared charges shared by the dense and ACA routes: geometry, rules and
// the per-charge host maps live on the device; only primitives cross H2D.
struct FlatPrepared {
    Buffer<unsigned long long> pairCounts;
    Buffer<double> cells,faces;Buffer<int> hosts,kinds,exponents,invalid,outerCount,lowCount;
    Buffer<FlatRulePoint> tet,tri,tetLow,triLow;Buffer<FlatCharge> charges;Buffer<double> qp,qw,lp,lw;
    Buffer<radia_hdiv_python::P1ChargeSource> p1;Buffer<int> cellNonP1,faceNonP1;
    Buffer<double> gl,gw;Buffer<int> cellNumbers,faceNumbers;Buffer<HexImage> images;
    std::size_t n=0,stride=0,lowStride=0;double farFactor=1e30;bool curved=false,hex=false,fp32Pairs=false;HexPrepared hexPrepared;
    // Every buffer prepare() allocates, uploads included, so one reserve check
    // covers them; the HEX pair table is sized and checked inside prepare().
    static std::size_t workspaceBytes(const FlatBlock& block){
        const auto n=block.charges();
        const std::size_t countBytes=block.fp32Pairs?2*sizeof(unsigned long long):0;
        if(block.hex){const std::size_t hosts=block.cellCount()+block.faceCount(),nOut=block.ruleOut.size();
            const auto lattices=checkedProduct(block.cells.size()+block.faces.size(),sizeof(double));
            const auto perHost=checkedProduct(hosts,checkedProduct(4*nOut*nOut*nOut+8,sizeof(double))+2*sizeof(int)+1+2*sizeof(std::size_t));
            const auto coefficients=checkedProduct(checkedProduct(block.cellCount(),27*84)+checkedProduct(block.faceCount(),9*35),sizeof(double));
            const auto images=flatSum(checkedProduct(block.images.size(),sizeof(HexImage)),checkedProduct(checkedProduct(hosts,block.images.size()),2*sizeof(std::size_t)));
            return flatSum(flatSum(flatSum(lattices,perHost),images),flatSum(coefficients,checkedProduct(n,4*sizeof(int))+checkedProduct(block.hostTypes.size(),sizeof(int))+sizeof(int)+countBytes));}
        const std::size_t stride=std::max(block.tet.size(),block.tri.size()),lowStride=std::max<std::size_t>(1,std::max(block.tetLow.size(),block.triLow.size()));
        const auto points=checkedProduct(checkedProduct(n,stride),4*sizeof(double)),low=checkedProduct(checkedProduct(n,lowStride),4*sizeof(double));
        const auto rules=checkedProduct(block.tet.size()+block.tri.size()+block.tetLow.size()+block.triLow.size(),sizeof(FlatRulePoint));
        const auto uploads=checkedProduct(block.cells.size()+block.faces.size(),sizeof(double))+checkedProduct(n,5*sizeof(int))+rules;
        const auto p1=flatSum(checkedProduct(n,sizeof(radia_hdiv_python::P1ChargeSource)),
            checkedProduct(block.cellCount()+block.faceCount(),sizeof(int)));
        const auto curved=flatSum(checkedProduct(block.gl.size()+block.gw.size(),sizeof(double)),
            checkedProduct(block.cellNumbers.size()+block.faceNumbers.size(),sizeof(int)));
        return flatSum(flatSum(flatSum(checkedProduct(n,sizeof(FlatCharge)+2*sizeof(int))+sizeof(int)+countBytes,flatSum(points,low)),uploads),
                       flatSum(flatSum(p1,curved),checkedProduct(block.images.size(),sizeof(HexImage))));
    }
    int flag(cudaStream_t stream,HostVector<FlatTransfer>& transfers,const char* payload){int value=0;
        check(cudaMemcpyAsync(&value,invalid.data,sizeof(int),cudaMemcpyDeviceToHost,stream));
        check(cudaStreamSynchronize(stream));transfers.push_back({payload,"D2H",sizeof(int)});return value;}
    void readPairCounts(cudaStream_t stream,HostVector<FlatTransfer>& transfers,std::array<unsigned long long,2>& counts){
        if(!fp32Pairs)return;
        const auto bytes=counts.size()*sizeof(counts[0]);
        check(cudaMemcpyAsync(counts.data(),pairCounts.data,bytes,cudaMemcpyDeviceToHost,stream));
        check(cudaStreamSynchronize(stream));
        transfers.push_back({"pair_precision_counts","D2H",bytes});
    }
    // allPairs: the dense route tabulates every HEX host pair; ACA and the
    // diagnostic only the near candidates and evaluate far entries on demand.
    void prepare(const FlatBlock& block,cudaStream_t stream,HostVector<FlatTransfer>& transfers,std::size_t& launches,int& invalidCode,bool allPairs){
        n=block.charges();farFactor=block.farFactor;curved=block.curved;hex=block.hex;fp32Pairs=block.fp32Pairs;
        if(fp32Pairs){
            pairCounts.allocate(2);
            check(cudaMemsetAsync(pairCounts.data,0,2*sizeof(unsigned long long),stream));
        }
        if(hex){hexPrepared.prepare(block,allPairs,stream,[&](const char* payload,const char* direction,std::size_t bytes){
                transfers.push_back({payload,direction,bytes});},launches,invalidCode,allPairs&&fp32Pairs);
            invalid.upload(HostVector<int>{0});transfers.push_back({"invalid_flag","H2D",sizeof(int)});return;}
        stride=std::max(block.tet.size(),block.tri.size());lowStride=std::max<std::size_t>(1,std::max(block.tetLow.size(),block.triLow.size()));
        auto upload=[&](auto& buffer,const auto& values,const char* payload){
            if(values.empty())return;buffer.upload(values);
            transfers.push_back({payload,"H2D",checkedProduct(values.size(),sizeof(values[0]))});};
        upload(cells,block.cells,curved?"cell_p2_nodes_m":"cell_vertices_m");upload(faces,block.faces,curved?"face_p2_nodes_m":"face_vertices_m");
        upload(hosts,block.host,"charge_host");upload(kinds,block.kind,"charge_kind");upload(exponents,block.expo,"charge_exponents");
        upload(tet,block.tet,"tet_rule");upload(tri,block.tri,"tri_rule");upload(tetLow,block.tetLow,"tet_low_rule");upload(triLow,block.triLow,"tri_low_rule");
        upload(invalid,HostVector<int>{0},"invalid_flag");upload(images,block.images,"image_transforms");
        if(curved){upload(gl,block.gl,"curve_gauss_points");upload(gw,block.gw,"curve_gauss_weights");
            upload(cellNumbers,block.cellNumbers,"cell_vertex_numbers");upload(faceNumbers,block.faceNumbers,"face_vertex_numbers");}
        charges.allocate(n);outerCount.allocate(n);lowCount.allocate(n);
        qp.allocate(checkedProduct(n,3*stride));qw.allocate(checkedProduct(n,stride));
        lp.allocate(checkedProduct(n,3*lowStride));lw.allocate(checkedProduct(n,lowStride));
        // Every host flag is cleared on the device; a face-free or cell-free block keeps a one-int buffer.
        const std::size_t cellCount=block.cellCount(),faceCount=block.faceCount();
        p1.allocate(n);cellNonP1.allocate(std::max<std::size_t>(1,cellCount));faceNonP1.allocate(std::max<std::size_t>(1,faceCount));
        check(cudaMemsetAsync(cellNonP1.data,0,std::max<std::size_t>(1,cellCount)*sizeof(int),stream));
        check(cudaMemsetAsync(faceNonP1.data,0,std::max<std::size_t>(1,faceCount)*sizeof(int),stream));
        if(curved)prepareCurvedCharges<<<unsigned((n+127)/128),128,0,stream>>>(n,cells.data,cellCount,faces.data,faceCount,
            cellNumbers.data,faceNumbers.data,hosts.data,kinds.data,exponents.data,tet.data,int(block.tet.size()),tri.data,int(block.tri.size()),
            tetLow.data,int(block.tetLow.size()),triLow.data,int(block.triLow.size()),stride,lowStride,
            charges.data,qp.data,qw.data,outerCount.data,lp.data,lw.data,lowCount.data,invalid.data);
        else prepareFlatCharges<<<unsigned((n+127)/128),128,0,stream>>>(n,cells.data,cellCount,faces.data,faceCount,
            hosts.data,kinds.data,exponents.data,tet.data,int(block.tet.size()),tri.data,int(block.tri.size()),
            tetLow.data,int(block.tetLow.size()),triLow.data,int(block.triLow.size()),stride,lowStride,
            charges.data,qp.data,qw.data,outerCount.data,lp.data,lw.data,lowCount.data,p1.data,cellNonP1.data,faceNonP1.data,invalid.data);
        check(cudaGetLastError());++launches;
        if((invalidCode=flag(stream,transfers,"prepare_flag"))!=0)
            throw std::invalid_argument(invalidCode==2?"Flat device Gram supports cell degree <= 1 and face degree <= 2 only"
                                                       :"Invalid flat charge host, kind, exponent or degenerate geometry");
    }
    FlatDevice device()const{return {charges.data,qp.data,qw.data,lp.data,lw.data,n,stride,lowStride,outerCount.data,lowCount.data,farFactor,
        p1.data,cellNonP1.data,faceNonP1.data,curved,cells.data,faces.data,gl.data,gw.data,int(gl.size),hex,hexPrepared.d,images.data,int(images.size),fp32Pairs,pairCounts.data};}
};
inline void flatReserve(std::size_t bytes,const char* what){
    std::size_t free,total;check(cudaMemGetInfo(&free,&total));
    if(!fitsAboveReserve(free,total,bytes))throw std::runtime_error(what);
}
// Deferred-dense oracle for Resident::materializeDeferred: writes the
// normalized Gram and its sigma = sqrt(raw diagonal) on the resident stream.
class FlatGramOracle {
    const FlatBlock& block;
public:
    HostVector<FlatTransfer> transfers{HostFaultAllocator<FlatTransfer>("flat.transfers")};
    std::size_t ownedBytes=0,launches=0;int invalidCode=0;
    std::array<unsigned long long,2> pairCounts{};
    explicit FlatGramOracle(const FlatBlock& b):block(b){block.validate();}
    template<class Rule>static std::size_t ruleBytes(const Rule& r){return checkedProduct(r.size(),sizeof(FlatRulePoint));}
    void fillDense(const Plan& p,double* coefficients,const std::size_t*,double* scale,cudaStream_t stream){
        const auto n=block.charges();
        if(p.n!=n||p.directions.size()!=1||p.deferredDense.size()!=1||!p.deferredLowrank.empty()||p.coefficientCount!=checkedProduct(n,n))
            throw std::invalid_argument("Flat Gram requires one deferred dense charge block");
        const auto& span=p.deferredDense[0];
        if(span.row||span.column||span.rows!=n||span.columns!=n||span.offset)
            throw std::invalid_argument("Flat Gram dense span mismatch");
        for(std::size_t i=0;i<n;++i)if(p.permutation[i]!=i)throw std::invalid_argument("Flat Gram requires identity charge order");
        ownedBytes=FlatPrepared::workspaceBytes(block);flatReserve(ownedBytes,"Flat Gram GPU reserve would be exceeded");
        FlatPrepared prepared;prepared.prepare(block,stream,transfers,launches,invalidCode,true);
        const FlatDevice device=prepared.device();
        // Bounded launches keep each kernel short on display-attached GPUs.
        const auto entries=checkedProduct(n,n);constexpr std::size_t batch=std::size_t(1)<<16;
        if((entries+255)/256>std::size_t(INT_MAX))throw std::invalid_argument("Flat dense Gram exceeds the CUDA grid range");
        for(std::size_t first=0;first<entries;first+=batch){const auto here=std::min(batch,entries-first);
            assembleFlatGram<<<unsigned((here+127)/128),128,0,stream>>>(device,first,here,coefficients,prepared.invalid.data);
            check(cudaGetLastError());check(cudaStreamSynchronize(stream));++launches;}
        flatPhysicalScale<<<unsigned((n+255)/256),256,0,stream>>>(device,coefficients,scale,prepared.invalid.data);check(cudaGetLastError());++launches;
        if((invalidCode=prepared.flag(stream,transfers,"energy_flag"))!=0)throw std::runtime_error("Flat device Gram produced a nonfinite entry or nonpositive self-energy");
        normalizeAnalytic<<<unsigned((entries+255)/256),256,0,stream>>>(n,coefficients,scale);check(cudaGetLastError());++launches;
        check(cudaStreamSynchronize(stream));
        prepared.readPairCounts(stream,transfers,pairCounts);
    }
};
} // namespace radia_hmatrix_cuda
