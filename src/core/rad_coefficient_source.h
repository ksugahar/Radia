#ifndef RAD_COEFFICIENT_SOURCE_H
#define RAD_COEFFICIENT_SOURCE_H

#include <memory>

class radTg;
template<class T> class radTHandle;

namespace radia::ngsolve_bridge {

class CoefficientSource {
public:
    // Existing native callers pass a registry key. Python factories retain the source.
    CoefficientSource(int key) : key_(key) {}
    static CoefficientSource Retain(int key);
    int Key() const { return key_; }

    int Field(double* flux, double* strength, int count, double* points, bool parallel = false) const;
    int VectorPotential(double* output, int count, double* points, bool parallel = false) const;
    void RequireScalarPotential() const;
    int ScalarPotential(double* output, int count, double* points, bool parallel = false) const;

private:
    int key_;
    std::shared_ptr<const radTHandle<radTg>> owner_;
};

}

#endif
