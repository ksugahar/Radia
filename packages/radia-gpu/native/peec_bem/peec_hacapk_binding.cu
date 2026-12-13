#include "resident_peec_fixed.cuh"

#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <memory>

namespace py = pybind11;

namespace {
using radia_peec_device::ResidentPEEC;
using radia_peec_device::Segment;
using radia_device_aca::Buffer;
using radia_device_krylov::DeviceScalar;
using radia_device_krylov::check;

template<class T> using Array = py::array_t<T,py::array::c_style|py::array::forcecast>;

template<class T>
void check_vector(const Array<T>& input, py::ssize_t n, const char* name) {
    if (input.ndim()!=1 || input.shape(0)!=n)
        throw std::invalid_argument(std::string(name)+" must have one value per segment");
}

std::vector<Segment> geometry(const Array<double>& centers,const Array<double>& directions,
        const Array<double>& lengths,const Array<double>& widths,const Array<double>& heights,
        const Array<double>& sigmas) {
    const auto n=lengths.size();
    if (centers.ndim()!=2 || directions.ndim()!=2 || centers.shape(0)!=n ||
        directions.shape(0)!=n || centers.shape(1)!=3 || directions.shape(1)!=3)
        throw std::invalid_argument("expected one three-dimensional center and direction per segment");
    check_vector(lengths,n,"lengths");
    check_vector(widths,n,"widths");
    check_vector(heights,n,"heights");
    check_vector(sigmas,n,"sigmas");
    std::vector<Segment> input(n);
    for (py::ssize_t i=0;i<n;++i) {
        const auto* c=centers.data()+3*i;
        const auto* d=directions.data()+3*i;
        input[i]={{c[0],c[1],c[2]},{d[0],d[1],d[2]},lengths.data()[i],
                  widths.data()[i],heights.data()[i],sigmas.data()[i]};
    }
    return input;
}

struct Blas {
    cublasHandle_t value;
    Blas() { check(cublasCreate(&value)); }
    ~Blas() { cublasDestroy(value); }
    Blas(const Blas&)=delete;
    Blas& operator=(const Blas&)=delete;
};

class PythonPEEC {
public:
    PythonPEEC(const Array<double>& centers,const Array<double>& directions,
               const Array<double>& lengths,const Array<double>& widths,const Array<double>& heights,
               const Array<double>& sigmas,int leaf_size,double epsilon)
        : n(lengths.size()), model(geometry(centers,directions,lengths,widths,heights,sigmas),
                                   leaf_size,epsilon) {}

    py::array_t<double> apply(const Array<double>& input) const {
        check_vector(input,n,"input");
        py::array_t<double> result(n);
        double* const output=result.mutable_data();
        const double* const source=input.data();
        {
            py::gil_scoped_release release;
            Buffer<double> x(n),y(n);
            check(cudaMemcpy(x.data(),source,n*sizeof(double),cudaMemcpyHostToDevice));
            model.apply_inductance(x.data(),y.data());
            check(cudaMemcpy(output,y.data(),n*sizeof(double),cudaMemcpyDeviceToHost));
        }
        return result;
    }

    py::tuple solve(double omega,const Array<std::complex<double>>& rhs,
                    const Array<double>& resistance,const Array<std::complex<double>>& added_z,
                    const Array<std::complex<double>>& seed,int max_iterations,double rtol) const {
        check_vector(rhs,n,"rhs");
        check_vector(resistance,n,"resistance");
        check_vector(added_z,n,"surface impedance");
        check_vector(seed,n,"initial current");
        std::vector<DeviceScalar> host_rhs(n),host_seed(n),host_z(n);
        for (py::ssize_t i=0;i<n;++i) {
            host_rhs[i]=radia_device_krylov::convert(rhs.data()[i]);
            host_seed[i]=radia_device_krylov::convert(seed.data()[i]);
            host_z[i]=radia_device_krylov::convert(added_z.data()[i]);
        }
        auto host_r=std::vector<double>(resistance.data(),resistance.data()+n);
        radia_device_krylov::Report report{};
        {
            py::gil_scoped_release release;
            Buffer<DeviceScalar> d_rhs(host_rhs), d_x(host_seed), d_z(host_z);
            Buffer<double> d_r(host_r);
            Blas blas;
            report=model.solve(blas.value,omega,d_x.data(),d_rhs.data(),d_r.data(),d_z.data(),
                               48,max_iterations,rtol);
            check(cudaMemcpy(host_seed.data(),d_x.data(),n*sizeof(DeviceScalar),cudaMemcpyDeviceToHost));
        }
        py::array_t<std::complex<double>> current(n);
        for (py::ssize_t i=0;i<n;++i)
            current.mutable_data()[i]={cuCreal(host_seed[i]),cuCimag(host_seed[i])};
        py::dict ledger;
        ledger["solve_inputs_H2D_bytes"]=3*n*sizeof(DeviceScalar)+n*sizeof(double);
        ledger["solve_result_D2H_bytes"]=n*sizeof(DeviceScalar);
        ledger["krylov_scalar_D2H_bytes"]=report.scalar_readback_bytes;
        ledger["krylov_scalar_parameters_bytes"]=report.scalar_parameter_bytes;
        return py::make_tuple(current,report.iterations,report.relative_residual,ledger);
    }

    py::dict stats() const {
        const auto ledger=model.stats();
        py::dict result;
        result["geometry_H2D_bytes"]=n*sizeof(Segment);
        result["structure_H2D_bytes"]=ledger.structure_host_to_device;
        result["rank_status_D2H_bytes"]=ledger.ranks_device_to_host;
        result["dense_promotions"]=ledger.dense_promotions;
        result["compressed_leaves"]=ledger.compressed_leaves;
        result["coefficient_bytes"]=ledger.coefficient_slots*sizeof(double);
        return result;
    }

private:
    py::ssize_t n;
    ResidentPEEC model;
};
} // namespace

PYBIND11_MODULE(_peec_hacapk_cuda,m) {
    py::class_<PythonPEEC>(m,"ResidentPEEC")
        .def(py::init<const Array<double>&,const Array<double>&,const Array<double>&,
                      const Array<double>&,const Array<double>&,const Array<double>&,int,double>(),
             py::arg("centers"),py::arg("directions"),py::arg("lengths"),
             py::arg("widths"),py::arg("heights"),py::arg("sigmas"),
             py::arg("leaf_size"),py::arg("aca_eps"))
        .def("apply",&PythonPEEC::apply)
        .def("solve",&PythonPEEC::solve)
        .def("stats",&PythonPEEC::stats);
}
