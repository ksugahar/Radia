#include "rad_beam_dynamics_pybind.h"

#include "rad_beam_dynamics.h"

#include "rad_nanobind_array.h"

#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/unique_ptr.h>
#include <nanobind/stl/vector.h>

#include <memory>
#include <stdexcept>
#include <string>

namespace py = nanobind;

namespace {

using radia::beam::Vec3;

Vec3 ReadVec3(const py::object& value, const char* name) {
    radia::ConstNumpyArray<double> array;
    try {
        array = radia::ContiguousNumpyInput<double>(value);
    } catch (const py::builtin_exception&) {
        throw std::invalid_argument(std::string(name) +
                                    " must be a real array");
    }
    if (array.ndim() != 1 || array.shape(0) != 3)
        throw std::invalid_argument(std::string(name) +
                                    " must have shape (3,)");
    const double* data = array.data();
    return {data[0], data[1], data[2]};
}

radia::MutableNumpyArray<double> Vec3Array(const Vec3& value) {
    auto result = radia::NumpyOutput<double>({3});
    result.data()[0] = value.x;
    result.data()[1] = value.y;
    result.data()[2] = value.z;
    return result;
}

radia::beam::IndependentVariable ReadIndependentVariable(
        const std::string& value) {
    if (value == "time") return radia::beam::IndependentVariable::time;
    if (value == "path_length")
        return radia::beam::IndependentVariable::path_length;
    if (value == "azimuth")
        return radia::beam::IndependentVariable::azimuth;
    throw std::invalid_argument(
        "independent must be 'time', 'path_length', or 'azimuth'");
}

std::string IndependentVariableName(
        radia::beam::IndependentVariable value) {
    if (value == radia::beam::IndependentVariable::time) return "time";
    if (value == radia::beam::IndependentVariable::path_length)
        return "path_length";
    return "azimuth";
}

std::string DomainStatusName(radia::beam::DomainStatus value) {
    switch (value) {
    case radia::beam::DomainStatus::inside:
        return "inside";
    case radia::beam::DomainStatus::outside:
        return "outside";
    case radia::beam::DomainStatus::boundary:
        return "boundary";
    case radia::beam::DomainStatus::invalid:
        return "invalid";
    }
    return "invalid";
}

}  // namespace

void ExportBeamDynamics(py::module_& module) {
    using namespace radia::beam;

    py::class_<ParticleSpecies>(module, "BeamParticleSpecies")
        .def(py::new_([](double charge_c, double rest_mass_kg,
                         std::string name) {
                 ParticleSpecies value{charge_c, rest_mass_kg,
                                       std::move(name)};
                 // The reference factory is also the canonical species
                 // validation boundary.
                 (void)ReferenceParticle::FromKineticEnergyEV(value, 0.0);
                 return value;
             }),
             py::arg("charge_c"), py::arg("rest_mass_kg"),
             py::arg("name") = "custom")
        .def_static("proton", &ParticleSpecies::Proton)
        .def_static("electron", &ParticleSpecies::Electron)
        .def_ro("charge_c", &ParticleSpecies::charge_c)
        .def_ro("rest_mass_kg", &ParticleSpecies::rest_mass_kg)
        .def_ro("name", &ParticleSpecies::name);

    py::class_<ReferenceParticle>(module, "BeamReferenceParticle")
        .def_static("from_kinetic_energy_ev",
                    &ReferenceParticle::FromKineticEnergyEV,
                    py::arg("species"), py::arg("kinetic_energy_ev"))
        .def_ro("species", &ReferenceParticle::species)
        .def_ro("kinetic_energy_j",
                      &ReferenceParticle::kinetic_energy_j)
        .def_ro("momentum_kg_m_s",
                      &ReferenceParticle::momentum_kg_m_s)
        .def_ro("magnetic_rigidity_t_m",
                      &ReferenceParticle::magnetic_rigidity_t_m);

    py::class_<CartesianState>(module, "BeamCartesianState")
        .def(py::new_([](py::object position_m,
                         py::object kinetic_momentum_kg_m_s,
                         double time_s, double path_length_m) {
                 CartesianState value;
                 value.position_m = ReadVec3(position_m, "position_m");
                 value.kinetic_momentum_kg_m_s = ReadVec3(
                     kinetic_momentum_kg_m_s,
                     "kinetic_momentum_kg_m_s");
                 value.time_s = time_s;
                 value.path_length_m = path_length_m;
                 return value;
             }),
             py::arg("position_m").none(),
             py::arg("kinetic_momentum_kg_m_s").none(), py::arg("time_s") = 0.0,
             py::arg("path_length_m") = 0.0)
        .def_prop_rw(
            "position_m",
            [](const CartesianState& value) {
                return Vec3Array(value.position_m);
            },
            [](CartesianState& value, py::object input) {
                value.position_m = ReadVec3(input, "position_m");
            })
        .def_prop_rw(
            "kinetic_momentum_kg_m_s",
            [](const CartesianState& value) {
                return Vec3Array(value.kinetic_momentum_kg_m_s);
            },
            [](CartesianState& value, py::object input) {
                value.kinetic_momentum_kg_m_s = ReadVec3(
                    input, "kinetic_momentum_kg_m_s");
            })
        .def_rw("time_s", &CartesianState::time_s)
        .def_rw("path_length_m", &CartesianState::path_length_m);

    py::class_<FieldSample>(module, "BeamFieldSample")
        .def_prop_ro("electric_v_m", [](const FieldSample& value) {
            return Vec3Array(value.electric_v_m);
        })
        .def_prop_ro("magnetic_t", [](const FieldSample& value) {
            return Vec3Array(value.magnetic_t);
        })
        .def_prop_ro("domain_status", [](const FieldSample& value) {
            return DomainStatusName(value.domain_status);
        });

    py::class_<Field>(module, "BeamField")
        .def("evaluate",
             [](const Field& field, py::object position_m, double time_s,
                bool electric, bool magnetic) {
                 return field.Evaluate(ReadVec3(position_m, "position_m"),
                                       time_s, {electric, magnetic});
             },
             py::arg("position_m").none(), py::arg("time_s") = 0.0,
             py::arg("electric") = true, py::arg("magnetic") = true)
        .def_prop_ro("type_name", &Field::TypeName);

    py::class_<ZeroField, Field>(
        module, "BeamZeroField")
        .def(py::init<>());

    py::class_<UniformField, Field>(
        module, "BeamUniformField")
        .def(py::new_([](py::object magnetic_t, py::object electric_v_m) {
                 return std::make_shared<UniformField>(
                     ReadVec3(magnetic_t, "magnetic_t"),
                     ReadVec3(electric_v_m, "electric_v_m"));
             }),
             py::arg("magnetic_t").none(),
             py::arg("electric_v_m").none() = py::make_tuple(0.0, 0.0, 0.0))
        .def_prop_ro("magnetic_t", [](const UniformField& value) {
            return Vec3Array(value.MagneticFieldT());
        })
        .def_prop_ro("electric_v_m", [](const UniformField& value) {
            return Vec3Array(value.ElectricFieldVM());
        });

    py::class_<StateDerivative>(module, "BeamStateDerivative")
        .def_prop_ro("dposition_m",
             [](const StateDerivative& value) {
                 return Vec3Array(value.dposition_m);
             })
        .def_prop_ro("dkinetic_momentum_kg_m_s",
             [](const StateDerivative& value) {
                 return Vec3Array(value.dkinetic_momentum_kg_m_s);
             })
        .def_ro("dtime_s", &StateDerivative::dtime_s)
        .def_ro("dpath_length_m", &StateDerivative::dpath_length_m)
        .def_ro("field", &StateDerivative::field);

    py::class_<InvariantReport>(module, "BeamInvariantReport")
        .def_ro("momentum_kg_m_s",
                      &InvariantReport::momentum_kg_m_s)
        .def_ro("relativistic_gamma",
                      &InvariantReport::relativistic_gamma)
        .def_ro("kinetic_energy_j",
                      &InvariantReport::kinetic_energy_j)
        .def_ro("speed_m_s", &InvariantReport::speed_m_s)
        .def_prop_ro("domain_status",
             [](const InvariantReport& value) {
                 return DomainStatusName(value.domain_status);
             });

    py::class_<Equation>(module, "BeamEquation")
        .def("rhs", &Equation::RHS, py::arg("independent_value"),
             py::arg("state"))
        .def("invariants", &Equation::Invariants, py::arg("state"))
        .def_prop_ro("independent",
             [](const Equation& value) {
                 return IndependentVariableName(value.Variable());
             });

    py::class_<LorentzEquation, Equation>(
        module, "BeamLorentzEquation")
        .def(py::new_([](ParticleSpecies species,
                         std::shared_ptr<Field> field,
                         const std::string& independent) {
                 return std::make_shared<LorentzEquation>(
                     std::move(species), std::move(field),
                     ReadIndependentVariable(independent));
             }),
             py::arg("species"), py::arg("field"),
             py::arg("independent") = "time")
        .def_prop_ro("species", &LorentzEquation::Species);

    py::class_<StepResult>(module, "BeamStepResult")
        .def_ro("independent_before",
                      &StepResult::independent_before)
        .def_ro("independent_after", &StepResult::independent_after)
        .def_ro("accepted_step", &StepResult::accepted_step)
        .def_ro("state_before", &StepResult::state_before)
        .def_ro("state_after", &StepResult::state_after)
        .def_ro("rhs_before", &StepResult::rhs_before)
        .def_ro("invariants_before", &StepResult::invariants_before)
        .def_ro("invariants_after", &StepResult::invariants_after);

    py::class_<Stepper>(module, "BeamStepper")
        .def("step", &Stepper::Step, py::arg("equation"),
             py::arg("independent_value"), py::arg("state"),
             py::arg("step"))
        .def_prop_ro("type_name", &Stepper::TypeName);

    py::class_<ClassicalRK4, Stepper>(
        module, "BeamClassicalRK4")
        .def(py::init<>());
    py::class_<Boris2, Stepper>(
        module, "BeamBoris2")
        .def(py::init<>());

    py::class_<TrackPlan>(module, "BeamTrackPlan")
        .def(py::init<>())
        .def_rw("start", &TrackPlan::start)
        .def_rw("stop", &TrackPlan::stop)
        .def_rw("maximum_step", &TrackPlan::maximum_step)
        .def_rw("maximum_steps", &TrackPlan::maximum_steps);

    py::class_<StepRecord>(module, "BeamStepRecord")
        .def_ro("independent_value",
                      &StepRecord::independent_value)
        .def_ro("attempted_step", &StepRecord::attempted_step)
        .def_ro("accepted_step", &StepRecord::accepted_step)
        .def_ro("accepted", &StepRecord::accepted)
        .def_ro("state_before", &StepRecord::state_before)
        .def_ro("state_after", &StepRecord::state_after)
        .def_ro("rhs_before", &StepRecord::rhs_before)
        .def_ro("invariants_before", &StepRecord::invariants_before)
        .def_ro("invariants_after", &StepRecord::invariants_after);

    py::class_<TrajectorySummary>(module, "BeamTrajectorySummary")
        .def_ro("accepted_steps", &TrajectorySummary::accepted_steps)
        .def_ro("independent_start",
                      &TrajectorySummary::independent_start)
        .def_ro("independent_stop",
                      &TrajectorySummary::independent_stop)
        .def_ro("path_length_change_m",
                      &TrajectorySummary::path_length_change_m)
        .def_ro("momentum_conservation_applicable",
                      &TrajectorySummary::momentum_conservation_applicable)
        .def_ro("maximum_relative_momentum_error",
                      &TrajectorySummary::maximum_relative_momentum_error);

    py::class_<Trajectory>(module, "BeamTrajectory")
        .def_prop_ro("samples", &Trajectory::Samples)
        .def_prop_ro("steps", &Trajectory::Steps)
        .def_prop_ro("summary", &Trajectory::Summary);

    py::class_<Tracker>(module, "BeamTracker")
        .def(py::new_([](std::shared_ptr<Equation> equation,
                         std::shared_ptr<Stepper> stepper) {
                 return std::make_unique<Tracker>(std::move(equation),
                                                  std::move(stepper));
             }),
             py::arg("equation"), py::arg("stepper"))
        .def("step", &Tracker::Step, py::arg("independent_value"),
             py::arg("state"), py::arg("step"))
        .def("track",
             [](const Tracker& tracker, const CartesianState& initial_state,
                const TrackPlan& plan) {
                 py::gil_scoped_release release;
                 return tracker.Track(initial_state, plan);
             },
             py::arg("initial_state"), py::arg("plan"));
}
