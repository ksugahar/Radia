#pragma once

#include "rad_hacapk.h"

#include <array>
#include <cstdint>
#include <vector>

// One quadrature row per magnetization DOF. The first array holds sample
// positions and the second holds physical shape values times the volume weights.
class RadHDivCurrentCoupling final : public RadHACApKBase {
public:
    using Vec = std::array<double, 3>;

    RadHDivCurrentCoupling(const std::vector<int>& offsets,
                           const std::vector<double>& targets,
                           const std::vector<double>& weighted_shapes,
                           const std::vector<double>& vertices,
                           const std::vector<int>& tets,
                           const std::vector<double>& coefficients,
                           const std::vector<int>& dofs,
                           int current_count);
    RadHDivCurrentCoupling(const RadHDivCurrentCoupling&) = delete;
    RadHDivCurrentCoupling& operator=(const RadHDivCurrentCoupling&) = delete;

    int MagnetizationCount() const;
    int CurrentCount() const;
    double Entry(int magnetic, int current) const;
    void BuildCoupling(const RadHACApKParams& parameters);
    double GetInteractionMatrixElement(int row, int column) const override;
    std::vector<double> Apply(const std::vector<double>& input, bool transpose);

protected:
    void ExtractCoordinates() override;
    void InitializeInvChi() override;
    void OnBeforeBuild() override {}
    bool IsVariableDOF() const override { return false; }
    int GetUniformNFFC() const override { return 1; }

private:
    struct Face {
        double vertices[3][3];
        Vec normal;
    };
    struct Tet {
        Vec vertices[4];
        Vec center;
        Face faces[4];
    };
    struct Support {
        int tet;
        int opposite;
        double coefficient;
    };
    Vec Field(const Vec& point, const std::vector<Support>& support) const;
    void IntegrateFaces(const Vec& point, int element, Vec& normal_potential,
                        Vec& crossed_moment) const;
    void EntryBlock(int nr, int nc, const int* rows, const int* columns, double* out) const;

    const std::uint64_t generation_;
    std::vector<int> offsets_;
    std::vector<Vec> targets_;
    std::vector<Vec> shapes_;
    std::vector<Tet> tetrahedra_;
    std::vector<std::vector<Support>> supports_;
};
