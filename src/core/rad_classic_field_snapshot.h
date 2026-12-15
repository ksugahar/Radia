#pragma once

#include "rad_application.h"
#include "rad_arc_current.h"
#include "rad_arc_section.h"
#include "rad_classic_current_block_kernel.h"
#include "rad_filament.h"
#include "rad_group.h"
#include "rad_rectangular_block.h"

#include <array>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <typeinfo>
#include <vector>

namespace rad_classic_field {

using Index = std::int64_t;

struct SnapshotTransform : radTrans {
    explicit SnapshotTransform(const radTrans& transform) : radTrans(transform) {}

    std::array<double, 23> Row()
    {
        const auto& m = GetMatrix();
        const auto& inv = GetMatrix_inv();
        const auto& offset = GetVector();
        return {m.Str0.x,m.Str0.y,m.Str0.z,m.Str1.x,m.Str1.y,m.Str1.z,m.Str2.x,m.Str2.y,m.Str2.z,
                inv.Str0.x,inv.Str0.y,inv.Str0.z,inv.Str1.x,inv.Str1.y,inv.Str1.z,
                inv.Str2.x,inv.Str2.y,inv.Str2.z,offset.x,offset.y,offset.z,s,detM};
    }
};

struct SnapshotCurrentBlock : radTg3d {
    Vec3 center, dimensions, density;
    LengthRepair repair;

    void B_comp(radTField* field) override
    {
        if(density.x==0. && density.y==0. && density.z==0.) return;
        const auto& p = field->P;
        const auto corners = CurrentBlockCorners({p.x,p.y,p.z},center,dimensions,repair);
        const auto integral = CurrentBlockMoments(corners,repair).integral;
        const auto result = CurrentBlockField(density,integral);
        const TVector3d value(result.x,result.y,result.z);
        field->B += value;
        field->H += value;
    }
};

class FieldSourceSnapshot {
    enum Kind : Index { Group, Hexahedron, Filament, CurrentBlock, Arc };

    radThg root;
    std::vector<std::array<Index,5>> nodes;
    std::vector<std::array<Index,1>> multiplicities;
    std::vector<std::array<double,23>> transforms;
    std::vector<std::array<double,84>> magnets;
    std::vector<std::array<double,31>> filaments;
    std::vector<std::array<double,9>> blocks;
    std::vector<std::array<double,9>> arcs;
    std::vector<std::array<Index,1>> instance_nodes;
    std::vector<std::array<double,23>> instances;
    std::array<std::array<double,4>,1> length_repair;
    LengthRepair repair;
    static constexpr std::array<std::array<double,3>,1> arc_accuracy{
        {{RadArcSection::RelTol,RadArcSection::AbsTolScale,RadArcSection::ThinSectionRatio}}};

    std::vector<std::vector<Index>> children;
    std::size_t expansion_steps = 0;

    [[noreturn]] static void Unsupported(const std::string& path)
    {
        throw std::invalid_argument("Unsupported field source at " + path);
    }

    static Vec3 Vector(const TVector3d& v) { return {v.x,v.y,v.z}; }

    template<std::size_t width>
    static void Store(std::array<double,width>& row, std::size_t offset, const TVector3d& v)
    {
        row[offset]=v.x;
        row[offset+1]=v.y;
        row[offset+2]=v.z;
    }

    radThg Capture(radTg3d& source, Index parent, const std::string& path)
    {
        const Index node = Index(nodes.size());
        nodes.push_back({Group,0,parent,Index(transforms.size()),Index(source.g3dListOfTransform.size())});
        children.emplace_back();
        if(parent>=0) children[parent].push_back(node);

        for(const auto& link : source.g3dListOfTransform) {
            auto* transform = dynamic_cast<radTrans*>(link.Handler_g.rep);
            if(!transform || link.m<1) Unsupported(path + "/transform");
            transforms.push_back(SnapshotTransform(*transform).Row());
            multiplicities.push_back({link.m});
        }

        std::unique_ptr<radTg3d> captured;
        if(typeid(source)==typeid(radTGroup)) {
            const auto& group = static_cast<const radTGroup&>(source);
            auto copy = std::make_unique<radTGroup>();
            std::size_t ordinal = 0;
            for(const auto& entry : group.GroupMapOfHandlers) {
                const auto child_path = path + "/" + std::to_string(ordinal++);
                auto* leaf = dynamic_cast<radTg3d*>(entry.second.rep);
                if(!leaf) Unsupported(child_path);
                copy->AddElement(entry.first,Capture(*leaf,node,child_path));
            }
            captured = std::move(copy);
        } else if(typeid(source)==typeid(radTFlmLinCur)) {
            const auto& filament = static_cast<const radTFlmLinCur&>(source);
            auto row = std::array<double,31>{};
            Store(row,0,filament.StartPoint);
            Store(row,3,filament.EndPoint);
            row[6] = filament.I;
            row[7] = filament.FieldLength();
            const auto frame = SnapshotTransform(filament.FieldFrame()).Row();
            std::copy(frame.begin(),frame.end(),row.begin()+8);
            nodes[node][0] = Filament;
            nodes[node][1] = Index(filaments.size());
            filaments.push_back(row);
            captured = std::make_unique<radTFlmLinCur>(filament);
        } else if(typeid(source)==typeid(radTRecCur)) {
            const auto& block = static_cast<const radTRecCur&>(source);
            std::array<double,9> row{};
            Store(row,0,block.CentrPoint);
            Store(row,3,block.Dimensions);
            Store(row,6,block.J);
            nodes[node][0] = CurrentBlock;
            nodes[node][1] = Index(blocks.size());
            blocks.push_back(row);
            auto copy = std::make_unique<SnapshotCurrentBlock>();
            copy->center = Vector(block.CentrPoint);
            copy->dimensions = Vector(block.Dimensions);
            copy->density = Vector(block.J);
            copy->repair = repair;
            captured = std::move(copy);
        } else if(typeid(source)==typeid(radTArcCur)) {
            const auto& arc = static_cast<const radTArcCur&>(source);
            std::array<double,9> row{arc.CircleCentrPoint.x,arc.CircleCentrPoint.y,arc.CircleCentrPoint.z,
                arc.R_min,arc.R_max,arc.Phi_min,arc.Phi_max,arc.Height,arc.J_azim};
            nodes[node][0] = Arc;
            nodes[node][1] = Index(arcs.size());
            arcs.push_back(row);
            captured = std::make_unique<radTArcCur>(arc);
        } else if(typeid(source)==typeid(radTPolyhedron)) {
            const auto& magnet = static_cast<const radTPolyhedron&>(source);
            if(!magnet.IsHexahedron() || magnet.J_IsNotZero) Unsupported(path);
            nodes[node][0] = Hexahedron;
            nodes[node][1] = Index(magnets.size());
            auto copy = std::make_unique<radTPolyhedron>();
            copy->CentrPoint = magnet.CentrPoint;
            copy->Magn = magnet.Magn;
            copy->AmOfFaces = 6;
            copy->VectHandlePgnAndTrans.resize(6);
            std::array<double,84> row{};
            Store(row,0,magnet.CentrPoint);
            Store(row,3,magnet.Magn);
            for(int face=0;face<6;++face) {
                TVector3d vertices[4];
                int size = 0;
                if(!magnet.GetRealFaceVerts(face,vertices,size) || size!=4) {
                    const auto& face_data = magnet.VectHandlePgnAndTrans[face];
                    const auto& polygon = *face_data.PgnHndl.rep;
                    if(polygon.EdgePointsVector.size()!=4) Unsupported(path);
                    for(int v=0;v<4;++v) {
                        const auto& xy = polygon.EdgePointsVector[v];
                        vertices[v] = face_data.TransHndl.rep->TrPoint({xy.x,xy.y,polygon.CoordZ});
                    }
                }
                copy->mRealFaceNV.push_back(4);
                for(int v=0;v<4;++v) {
                    Store(row,12+face*12+v*3,vertices[v]);
                    copy->mRealFaceVerts.push_back(vertices[v]);
                }
                row[6+face] = copy->Sigma[face] = magnet.Sigma[face];
            }
            magnets.push_back(row);
            captured = std::move(copy);
        } else {
            Unsupported(path);
        }

        captured->EraseAllTransformations();
        for(const auto& link : source.g3dListOfTransform) {
            auto* transform = static_cast<radTrans*>(link.Handler_g.rep);
            radThg copy(transform->Type_Trans()==1 ?
                        static_cast<radTrans*>(new radIdentTrans()) : new radTrans(*transform));
            captured->AddTransform_OtherSide(link.m,copy);
        }
        return radThg(captured.release());
    }

    static radTrans DecodeTransform(const std::array<double,23>& t)
    {
        return radTrans({{t[0],t[1],t[2]},{t[3],t[4],t[5]},{t[6],t[7],t[8]}},
                        {{t[9],t[10],t[11]},{t[12],t[13],t[14]},{t[15],t[16],t[17]}},
                        {t[18],t[19],t[20]},t[22],t[21]);
    }

    void Expand(Index node, Index offset, const radTrans& outer)
    {
        if(++expansion_steps>8'000'000)
            throw std::length_error("Field source snapshot transform expansion is too large");
        const auto& entry = nodes[node];
        if(offset<entry[4]) {
            const Index index = entry[3]+offset;
            const auto transform = DecodeTransform(transforms[index]);
            const Index count = multiplicities[index][0];
            if(count==1) {
                Expand(node,offset+1,Product(outer,transform));
            } else {
                auto composed = outer;
                for(Index repeat=0;repeat<count;++repeat) {
                    Expand(node,offset+1,composed);
                    composed = Product(composed,transform);
                }
            }
        } else if(entry[0]==Group) {
            for(Index child : children[node]) Expand(child,0,outer);
        } else {
            if(instances.size()>=1'000'000)
                throw std::length_error("Field source snapshot exceeds one million instances");
            instance_nodes.push_back({node});
            instances.push_back(SnapshotTransform(outer).Row());
        }
    }

public:
    static constexpr int SchemaVersion = 1;

    FieldSourceSnapshot(radTApplication& app, int key)
        : repair{app.CnRep.AbsRand,app.CnRep.RelRand,app.CnRep.ZeroRand,app.CnRep.ActOnDoubles!=0}
    {
        radThg found;
        if(!app.ValidateElemKey(key,found)) Unsupported("root");
        auto* source = dynamic_cast<radTg3d*>(found.rep);
        if(!source) Unsupported("root");
        length_repair[0] = {repair.absolute,repair.relative,repair.zero,double(repair.enabled)};
        root = Capture(*source,-1,"root");
        Expand(0,0,radIdentTrans());
        children.clear();
    }

    template<class Emit> void Buffers(Emit emit) const
    {
        emit("nodes",nodes);
        emit("transforms",transforms);
        emit("multiplicities",multiplicities);
        emit("hexahedra",magnets);
        emit("filaments",filaments);
        emit("current_blocks",blocks);
        emit("arcs",arcs);
        emit("arc_accuracy",arc_accuracy);
        emit("instance_nodes",instance_nodes);
        emit("instance_transforms",instances);
        emit("length_repair",length_repair);
    }

    std::array<double,6> Evaluate(const double* p, bool b, bool h) const
    {
        constexpr double mu0 = 4. * 3.1415926535897932 * 1.e-7;
        radTFieldKey key{};
        key.B_ = b;
        key.H_ = h;
        const TVector3d zero(0.,0.,0.);
        radTField field(key,radTCompCriterium{},TVector3d(p[0],p[1],p[2]),zero,zero,zero,zero,0.);
        static_cast<radTg3d*>(root.rep)->B_genComp(&field);
        return {field.B.x*mu0,field.B.y*mu0,field.B.z*mu0,field.H.x,field.H.y,field.H.z};
    }
};

} // namespace rad_classic_field
