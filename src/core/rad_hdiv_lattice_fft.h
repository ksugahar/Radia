#ifndef RAD_HDIV_LATTICE_FFT_H
#define RAD_HDIV_LATTICE_FFT_H

#ifdef RADIA_BLAS_MKL
#include <mkl_dfti.h>
#include "rad_parallel.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <complex>
#include <cstddef>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <vector>

namespace radia_hdiv {

class LatticeFft {
    using Complex = std::complex<double>;

    struct Plans {
        DFTI_DESCRIPTOR_HANDLE kernel = nullptr;
        DFTI_DESCRIPTOR_HANDLE forward = nullptr;
        DFTI_DESCRIPTOR_HANDLE backward = nullptr;
        ~Plans()
        {
            if (kernel) DftiFreeDescriptor(&kernel);
            if (forward) DftiFreeDescriptor(&forward);
            if (backward) DftiFreeDescriptor(&backward);
        }
    };

public:
    static constexpr std::size_t channels = 20;

    struct ChargeWeight {
        std::size_t channel;
        std::size_t charge;
        std::array<std::size_t, 3> anchor;
        double weight;
    };

    // Generator fills a zeroed, row-major padded kernel for target minus source offsets.
    template<class Generator>
    LatticeFft(std::array<std::size_t, 3> logical, std::size_t charges,
               const std::vector<ChargeWeight>& scatter, std::size_t byteLimit,
               Generator generate)
        : charges_(charges)
    {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            if (!logical[axis] || logical[axis] > std::size_t(std::numeric_limits<MKL_LONG>::max()) / 2)
                throw std::invalid_argument("Lattice FFT axis exceeds the DFTI integer range");
            padded_[axis] = 2 * logical[axis] - 1;
        }
        const auto planes = Multiply(padded_[0], padded_[1]);
        realSize_ = Multiply(planes, padded_[2]);
        frequencySize_ = Multiply(planes, padded_[2] / 2 + 1);
        if (realSize_ > std::size_t(std::numeric_limits<MKL_LONG>::max()))
            throw std::invalid_argument("Lattice FFT strides exceed the DFTI integer range");

        const auto symbolCount = Multiply(channels * (channels + 1) / 2, frequencySize_);
        const auto workCount = Multiply(channels, frequencySize_);
        const auto complexBytes = Multiply(Add(symbolCount, Multiply(2, workCount)), sizeof(Complex));
        const auto realBytes = Multiply(Multiply(realSize_, channels + 1), sizeof(double));
        const auto scatterBytes = Multiply(scatter.size(), sizeof(IndexedWeight));
        if (Add(Add(complexBytes, realBytes), scatterBytes) > byteLimit)
            throw std::runtime_error("Lattice FFT allocation exceeds its byte budget");
        for (const auto& item : scatter) {
            if (item.channel >= channels || item.charge >= charges || !std::isfinite(item.weight))
                throw std::invalid_argument("Invalid lattice charge weight");
            for (std::size_t axis = 0; axis < 3; ++axis) {
                if (item.anchor[axis] >= logical[axis])
                    throw std::invalid_argument("Lattice charge anchor is outside the logical grid");
            }
        }

        Configure(plans_.kernel, false, 1);
        {
            FftThreadScope fftThreads;
            Configure(plans_.forward, false, channels);
            Configure(plans_.backward, true, channels);
        }
        real_.resize(Multiply(realSize_, channels));
        symbol_.resize(symbolCount);
        input_.resize(workCount);
        output_.resize(workCount);
        weights_.reserve(scatter.size());
        for (const auto& item : scatter) {
            const auto& a = item.anchor;
            weights_.push_back({item.channel, item.charge,
                (a[0] * padded_[1] + a[1]) * padded_[2] + a[2], item.weight});
        }
        std::sort(weights_.begin(), weights_.end(), [](const auto& a, const auto& b) {
            return a.channel < b.channel;
        });
        std::vector<double> kernel(realSize_);
        for (std::size_t a = 0, pair = 0; a < channels; ++a) {
            for (std::size_t b = a; b < channels; ++b, ++pair) {
                std::fill(kernel.begin(), kernel.end(), 0.0);
                generate(a, b, padded_, kernel);
                Check(DftiComputeForward(plans_.kernel, kernel.data(),
                                         symbol_.data() + pair * frequencySize_));
            }
        }
    }

    std::size_t Charges() const { return charges_; }

    struct ApplyTiming {
        double scatter = 0, forward = 0, product = 0, inverse = 0, gather = 0;
    };

    void Apply(const std::vector<double>& charge, double* result, std::size_t size)
    {
        ApplyImpl<false>(charge, result, size, nullptr);
    }

    ApplyTiming ProfileApply(const std::vector<double>& charge, double* result, std::size_t size)
    {
        ApplyTiming timing;
        ApplyImpl<true>(charge, result, size, &timing);
        return timing;
    }

private:
    template<bool profile>
    void ApplyImpl(const std::vector<double>& charge, double* result, std::size_t size,
                   ApplyTiming* timing)
    {
        using Clock = std::chrono::steady_clock;
        Clock::time_point start;
        const auto record = [&](double ApplyTiming::* phase) {
            if constexpr (profile) {
                const auto now = Clock::now();
                timing->*phase += std::chrono::duration<double>(now - start).count();
                start = now;
            }
        };
        if (charge.size() != charges_ || size != charges_ || !result)
            throw std::invalid_argument("Lattice FFT charge vector has the wrong length");
        std::lock_guard lock(mutex_);
        if constexpr (profile) start = Clock::now();
        std::fill(real_.begin(), real_.end(), 0.0);
        for (const auto& term : weights_)
            real_[term.channel * realSize_ + term.index] += term.weight * charge[term.charge];
        record(&ApplyTiming::scatter);
        FftThreadScope fftThreads;
        Check(DftiComputeForward(plans_.forward, real_.data(), input_.data()));
        record(&ApplyTiming::forward);
        // Keep all channel vectors for a frequency tile close to the product loop.
        // Tiles write disjoint frequency ranges and retain the original sum order.
        constexpr std::size_t tileSize = 512;
        const auto tileCount = (frequencySize_ + tileSize - 1) / tileSize;
        ngcore::ParallelFor(ngcore::IntRange(tileCount), [&](std::size_t tile) {
            const auto begin = tile * tileSize;
            const auto end = std::min(begin + tileSize, frequencySize_);
            for (std::size_t channel = 0; channel < channels; ++channel)
                std::fill(output_.data() + channel * frequencySize_ + begin,
                          output_.data() + channel * frequencySize_ + end, Complex{});
            for (std::size_t a = 0, pair = 0; a < channels; ++a) {
                auto* y = output_.data() + a * frequencySize_;
                const auto* source = input_.data() + a * frequencySize_;
                const auto* diagonal = symbol_.data() + pair++ * frequencySize_;
                for (std::size_t f = begin; f < end; ++f)
                    y[f] += diagonal[f] * source[f];
                for (std::size_t b = a + 1; b < channels; ++b, ++pair) {
                    const auto* kernel = symbol_.data() + pair * frequencySize_;
                    const auto* x = input_.data() + b * frequencySize_;
                    auto* transpose = output_.data() + b * frequencySize_;
                    for (std::size_t f = begin; f < end; ++f) {
                        y[f] += kernel[f] * x[f];
                        transpose[f] += std::conj(kernel[f]) * source[f];
                    }
                }
            }
        });
        record(&ApplyTiming::product);
        Check(DftiComputeBackward(plans_.backward, output_.data(), real_.data()));
        record(&ApplyTiming::inverse);
        std::fill_n(result, size, 0.0);
        for (const auto& term : weights_)
            result[term.charge] += term.weight * real_[term.channel * realSize_ + term.index];
        record(&ApplyTiming::gather);
    }

    class FftThreadScope {
        const int previous_ = radia_blas_set_num_threads_local(
            std::max(1, ngcore::TaskManager::GetNumThreads()));
    public:
        ~FftThreadScope() { radia_blas_set_num_threads_local(previous_); }
    };

    struct IndexedWeight {
        std::size_t channel, charge, index;
        double weight;
    };

    static std::size_t Add(std::size_t a, std::size_t b)
    {
        if (b > std::numeric_limits<std::size_t>::max() - a)
            throw std::overflow_error("Lattice FFT allocation size overflow");
        return a + b;
    }

    static std::size_t Multiply(std::size_t a, std::size_t b)
    {
        if (a && b > std::numeric_limits<std::size_t>::max() / a)
            throw std::overflow_error("Lattice FFT allocation size overflow");
        return a * b;
    }

    static void Check(MKL_LONG status)
    {
        if (status != DFTI_NO_ERROR)
            throw std::runtime_error(DftiErrorMessage(status));
    }

    void Configure(DFTI_DESCRIPTOR_HANDLE& descriptor, bool backward, MKL_LONG batches) const
    {
        const MKL_LONG dimensions[] = {
            static_cast<MKL_LONG>(padded_[0]), static_cast<MKL_LONG>(padded_[1]),
            static_cast<MKL_LONG>(padded_[2])};
        const auto complexLast = dimensions[2] / 2 + 1;
        const MKL_LONG realStrides[] = {0, dimensions[1] * dimensions[2], dimensions[2], 1};
        const MKL_LONG complexStrides[] = {0, dimensions[1] * complexLast, complexLast, 1};
        Check(DftiCreateDescriptor(&descriptor, DFTI_DOUBLE, DFTI_REAL, 3, dimensions));
        Check(DftiSetValue(descriptor, DFTI_PLACEMENT, DFTI_NOT_INPLACE));
        Check(DftiSetValue(descriptor, DFTI_CONJUGATE_EVEN_STORAGE, DFTI_COMPLEX_COMPLEX));
        Check(DftiSetValue(descriptor, DFTI_INPUT_STRIDES, backward ? complexStrides : realStrides));
        Check(DftiSetValue(descriptor, DFTI_OUTPUT_STRIDES, backward ? realStrides : complexStrides));
        if (batches > 1) {
            const auto realDistance = static_cast<MKL_LONG>(realSize_);
            const auto complexDistance = static_cast<MKL_LONG>(frequencySize_);
            Check(DftiSetValue(descriptor, DFTI_NUMBER_OF_TRANSFORMS, batches));
            Check(DftiSetValue(descriptor, DFTI_INPUT_DISTANCE, backward ? complexDistance : realDistance));
            Check(DftiSetValue(descriptor, DFTI_OUTPUT_DISTANCE, backward ? realDistance : complexDistance));
        }
        if (backward)
            Check(DftiSetValue(descriptor, DFTI_BACKWARD_SCALE, 1.0 / double(realSize_)));
        Check(DftiCommitDescriptor(descriptor));
    }

    std::size_t charges_;
    std::array<std::size_t, 3> padded_{};
    std::size_t realSize_ = 0, frequencySize_ = 0;
    Plans plans_;
    std::vector<IndexedWeight> weights_;
    std::vector<double> real_;
    std::vector<Complex> symbol_, input_, output_;
    std::mutex mutex_;
};

} // namespace radia_hdiv
#endif
#endif
