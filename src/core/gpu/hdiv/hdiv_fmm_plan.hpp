#pragma once
#include <cstddef>
#include <cstdint>

namespace radia_hdiv_python {
// Owned by the host SDK bridge. The numerical CUDA archive accesses only
// resident pointers and explicit enqueue/lifetime operations.
class PointFmmPlan {
public:
    virtual ~PointFmmPlan() = default;
    virtual std::size_t size() const = 0;
    virtual const int* leafOrder() const = 0;
    virtual std::uintptr_t sourcePointer() const = 0;
    virtual std::uintptr_t targetPointer() const = 0;
    virtual void* streamToken() const = 0;
    virtual void enqueue() = 0;
    virtual std::size_t exposedBufferBytes() const = 0;
};
inline constexpr char pointFmmCapsuleName[] = "radia.hdiv.point-fmm.r22";
}
