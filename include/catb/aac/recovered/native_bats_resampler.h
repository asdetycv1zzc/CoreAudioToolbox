#ifndef CATB_AAC_RECOVERED_NATIVE_BATS_RESAMPLER_H
#define CATB_AAC_RECOVERED_NATIVE_BATS_RESAMPLER_H

#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace catb::aac::recovered {

// CoreAudio's fixed-rate 'bats', quality 0, linear-phase SRC. This is the
// AudioConverter SRC, separate from the AAC codec's own input filter.
class NativeBatsResampler {
public:
    NativeBatsResampler(double inputRate, double outputRate,
                        std::uint32_t channels);

    std::size_t InputFramesNeeded(std::size_t outputFrames) const;
    std::size_t OutputFramesAvailable(std::size_t inputFrames = 0) const;

    // inputFrames must not exceed InputFramesNeeded(outputFrames). All supplied
    // input is retained. Input and output are interleaved, nonoverlapping float32.
    std::size_t ProcessInterleaved(const float* input, std::size_t inputFrames,
                                   float* output, std::size_t outputFrames);

    // Append the native prime-method-one tail once, after input and buffered
    // complete outputs are exhausted. Subsequent calls only drain that tail.
    void FinishInput();

private:
    void Admit(std::size_t& inputFrames, std::size_t& outputFrames) const;
    void Append(const float* input, std::size_t frames);
    void Apply(float* output, std::size_t frames);
    void Compact();

    std::uint32_t channels_;
    double step_;
    double inverseStep_;
    double position_ = 0.0;
    std::size_t taps_;
    std::size_t capacity_;
    std::size_t buffered_;
    bool finished_ = false;
    std::shared_ptr<const std::vector<float>> table_;
    std::vector<std::vector<float>> buffers_;
};

}  // namespace catb::aac::recovered

#endif
