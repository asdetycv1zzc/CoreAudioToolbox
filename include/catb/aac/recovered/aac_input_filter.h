#ifndef CATB_AAC_RECOVERED_AAC_INPUT_FILTER_H
#define CATB_AAC_RECOVERED_AAC_INPUT_FILTER_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace catb::aac::recovered {

// Equal-rate input FIR from 3D90E0/3F4280/3F4810. Samples use the native
// float domain; filtering belongs before psychoacoustic frame analysis.
class AacInputFilter {
public:
    // channelRecords is the first native 0x30 psychoacoustic channel record.
    bool Initialize(const void* channelRecords, std::uint32_t channelCount,
                    std::uint32_t sampleRate) noexcept;
    bool ProcessBlock(const float* const* input, float* const* output,
                      std::size_t frameCount) noexcept;

    bool Enabled() const noexcept { return tapCount_ != 0; }
    std::size_t DelayFrames() const noexcept { return delayFrames_; }

private:
    std::uint32_t channelCount_ = 0;
    std::size_t tapCount_ = 0;
    std::size_t delayFrames_ = 0;
    std::array<std::vector<float>, 2> coefficients_;
    std::array<std::vector<float>, 2> history_;
};

}  // namespace catb::aac::recovered

#endif
