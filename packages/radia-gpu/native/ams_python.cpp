/* SPDX-License-Identifier: MPL-2.0 */
#include "snapshot.hpp"
#include "rad_nanobind_array.h"
#include <nanobind/stl/string.h>
#include <mutex>
#include <memory>
namespace nb = nanobind;
namespace radia_gpu_ams_python {
using radia_sparse::Node;

Node snapshot(nb::handle value, int depth=0) {
    if (depth > 64) throw nb::value_error("snapshot nesting exceeds capacity");
    Node out;
    if (nb::isinstance<nb::dict>(value)) {
        out.kind=Node::record;
        for(auto item:nb::borrow<nb::dict>(value))
            out.fields[nb::cast<std::string>(item.first)]=snapshot(item.second,depth+1);
    } else if (nb::isinstance<nb::list>(value) || nb::isinstance<nb::tuple>(value)) {
        out.kind=Node::list;
        for(auto item:nb::borrow<nb::sequence>(value))
            out.children.push_back(snapshot(item,depth+1));
    } else if (nb::isinstance<nb::bool_>(value)) {
        out.kind=Node::logical;out.boolean=nb::cast<bool>(value);
    } else if (nb::isinstance<nb::str>(value)) {
        out.kind=Node::text;out.word=nb::cast<std::string>(value);
    } else if (nb::isinstance<nb::int_>(value) || nb::isinstance<nb::float_>(value)) {
        out.kind=Node::number;out.scalar=nb::cast<double>(value);
        out.real();
    } else if (nb::isinstance(value, nb::module_::import_("numpy").attr("ndarray"))) {
        radia::ConstNumpyArray<int> integers;
        radia::ConstNumpyArray<double> reals;
        if (nb::try_cast(value, integers, false)) {
            if (integers.ndim() != 1 || integers.size() > INT_MAX - 256)
                throw nb::value_error("contiguous one-dimensional snapshot array required");
            out.kind = Node::integers;
            out.count = integers.size();
            if (out.count) out.int_values.assign(integers.data(), integers.data() + out.count);
        } else if (nb::try_cast(value, reals, false)) {
            if (reals.ndim() != 1 || reals.size() > INT_MAX - 256)
                throw nb::value_error("contiguous one-dimensional snapshot array required");
            out.kind = Node::reals;
            out.count = reals.size();
            if (out.count) out.real_values.assign(reals.data(), reals.data() + out.count);
        } else throw nb::value_error("snapshot arrays require contiguous int32 or float64 dtype");
    } else throw nb::value_error("unsupported accelerator snapshot value");
    return out;
}

struct Resident {
    void* owner=nullptr;
    int n;
    std::string kind;
    std::mutex mutex;
    explicit Resident(nb::dict input) {
        Node data=snapshot(input);
        n=data.at("A").at("rows").integer();
        kind=data.at("schema").string();
        { nb::gil_scoped_release release;owner=radia_sparse::create(data); }
    }
    Resident(const Resident&)=delete;
    ~Resident(){radia_sparse::release(owner);}
    void close(){
        nb::gil_scoped_release release;std::lock_guard<std::mutex> lock(mutex);
        radia_sparse::release(owner);owner=nullptr;
    }
    nb::tuple run(radia::ConstNumpyArray<double> rhs, bool solve,
                  double tolerance=1e-12,int iterations=10000){
        if(rhs.ndim()!=1||rhs.size()!=n||!std::isfinite(tolerance)||tolerance<=0
                ||tolerance>1e-6||iterations<1||iterations>100000)
            throw nb::value_error("invalid sparse GPU operation inputs");
        std::vector<double> b(rhs.data(),rhs.data()+rhs.size());
        for(double value:b)if(!std::isfinite(value))throw nb::value_error("nonfinite RHS");
        auto output = radia::NumpyOutput<double>({n});auto p=output.data();radia_sparse::Stats stats;
        {
            // Acquire/release the owner lock while the GIL is released so close
            // and concurrent calls cannot invalidate buffers or deadlock.
            nb::gil_scoped_release release;std::lock_guard<std::mutex> lock(mutex);
            if(!owner)throw std::runtime_error("GPU hierarchy is closed");
            if(solve)stats=radia_sparse::solve(owner,b.data(),b.size(),p,tolerance,iterations);
            else radia_sparse::apply(owner,b.data(),b.size(),p);
        }
        nb::dict info;info["backend"]="gpu";info["precision"]="float64";
        info["preconditioner"]=kind;
        info["operation"]=solve?"solve":"preconditioner_apply";
        info["residual_checked"]=solve;info["transfer_included"]=true;
        if(solve){info["iterations"]=stats.iterations;info["true_relative_residual"]=stats.residual;}
        return nb::make_tuple(output,info);
    }
};
}  // namespace radia_gpu_ams_python
NB_MODULE(_gpu_ams,m){
    using Resident = radia_gpu_ams_python::Resident;
    m.doc()="Radia-owned FP64 AMG cycles; no MATLAB or NGSolve ABI";
    nb::class_<Resident>(m,"Resident")
        .def(nb::init<nb::dict>())
        .def("close",&Resident::close)
        .def("solve",[](Resident& r,radia::ConstNumpyArray<double> b,double t,int k){return r.run(b,true,t,k);},
             nb::arg("rhs").noconvert(),nb::arg("tolerance"),nb::arg("max_iterations"))
        .def("apply",[](Resident& r,radia::ConstNumpyArray<double> b){return r.run(b,false);},
             nb::arg("rhs").noconvert());
}
