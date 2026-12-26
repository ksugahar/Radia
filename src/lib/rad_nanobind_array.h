#pragma once

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/complex.h>

#include <complex>
#include <cstdint>
#include <initializer_list>
#include <type_traits>

namespace radia {

template <typename T>
using ConstNumpyArray = nanobind::ndarray<nanobind::numpy, const T,
                                         nanobind::c_contig, nanobind::device::cpu>;

template <typename T>
ConstNumpyArray<T> ContiguousNumpyInput(nanobind::handle input) {
    namespace nb = nanobind;
    ConstNumpyArray<T> array;
    if (nb::try_cast(input, array, false)) {
        return array;
    }

    if (input.is_none()) {
        throw nb::type_error("expected an array-like argument, got None");
    }

    // asarray preserves the dimensionality of scalars.
    const char* dtype;
    if constexpr (std::is_same_v<T, double>) {
        dtype = "float64";
    } else if constexpr (std::is_same_v<T, int>) {
        static_assert(sizeof(int) == 4);
        dtype = "int32";
    } else if constexpr (std::is_same_v<T, std::int64_t>) {
        dtype = "int64";
    } else {
        static_assert(std::is_same_v<T, std::complex<double>>);
        dtype = "complex128";
    }

    try {
        auto converted = nb::module_::import_("numpy").attr("asarray")(
            input, nb::arg("dtype") = dtype, nb::arg("order") = "C");
        return nb::cast<ConstNumpyArray<T>>(converted, false);
    } catch (nb::python_error& error) {
        if (error.matches(PyExc_TypeError) || error.matches(PyExc_ValueError) ||
            error.matches(PyExc_OverflowError)) {
            throw nb::type_error("expected an array-like argument convertible to the required dtype");
        }
        throw;
    }
}

template <typename T>
using MutableNumpyArray = nanobind::ndarray<nanobind::numpy, T, nanobind::c_contig, nanobind::device::cpu>;

template <typename T>
MutableNumpyArray<T> NumpyOutput(std::initializer_list<std::ptrdiff_t> shape) {
    namespace nb = nanobind;
    static_assert(std::is_same_v<T, double> || std::is_same_v<T, int> ||
                  std::is_same_v<T, std::complex<double>>);
    nb::list dims;
    for (auto dim : shape) dims.append(dim);
    const auto dtype = std::is_same_v<T, double> ? "float64" :
                       std::is_same_v<T, int> ? "int32" : "complex128";
    return nb::cast<MutableNumpyArray<T>>(
        nb::module_::import_("numpy").attr("empty")(nb::tuple(dims), nb::arg("dtype") = dtype), false);
}

// Checked view of a Python container: a wrong type raises TypeError with its name.
template <typename Container>
Container CheckedContainer(nanobind::handle value, const char* message) {
    if (!nanobind::isinstance<Container>(value)) throw nanobind::type_error(message);
    return nanobind::borrow<Container>(value);
}

template <std::size_t Rank, typename... Args>
auto CheckedNumpyView(const nanobind::ndarray<Args...>& array) {
    if (array.ndim() != Rank)
        throw nanobind::value_error("array has the wrong number of dimensions");
    return array.template view<nanobind::ndim<Rank>>();
}

// The view does not own the data, so the array must outlive it.
template <std::size_t Rank, typename... Args>
auto CheckedNumpyView(const nanobind::ndarray<Args...>&&) = delete;

}  // namespace radia
