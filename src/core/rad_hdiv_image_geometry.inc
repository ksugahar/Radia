// Included under the caller's CPU or device function qualifier.
namespace radia_hdiv_image {

RADIA_HDIV_IMAGE_KERNEL inline bool NodesFixedByReflection(
    int mask, const double* nodes, int count)
{
    for (int node = 0; node < count; ++node)
        for (int axis = 0; axis < 3; ++axis)
            if ((mask & (1 << axis)) && nodes[3 * node + axis] != 0.0)
                return false;
    return true;
}

}  // namespace radia_hdiv_image
