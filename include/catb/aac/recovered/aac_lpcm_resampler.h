#ifndef CATB_AAC_RECOVERED_AAC_LPCM_RESAMPLER_H
#define CATB_AAC_RECOVERED_AAC_LPCM_RESAMPLER_H

#include <cstddef>
#include <cstdint>
#include <vector>

namespace catb::aac::recovered {

// Streaming Kaiser-windowed polyphase LPCM resampler adapted from QAAC's
// built-in PolyphaseResampler. Buffers and filter history are owned by this
// object and persist across Process calls.
class AacLpcmResampler {
public:
    AacLpcmResampler() noexcept = default;

    // Configures one or two planar float channels. Returns false for invalid or
    // resource-exceeding rates; failure leaves the object unusable until a later
    // successful Initialize call.
    bool Initialize(double inputSampleRate, double outputSampleRate,
                    std::uint32_t channelCount) noexcept;

    // Streams planar float frames. Input/output channel pointers must not overlap.
    // Set endOfInput on the final input chunk and keep passing any unconsumed
    // suffix until inputFramesConsumed equals inputFrames. Once all final input
    // is consumed, call again with zero input to drain the padded filter tail.
    // A successful call may consume or produce fewer frames than requested.
    // A false result indicates invalid arguments or an internal position/allocation
    // failure. Invalid-argument returns leave state unchanged; internal failures
    // poison the object and require another Initialize call before reuse.
    bool Process(const float* const* inputPlanar,
                 std::size_t inputFrames,
                 bool endOfInput,
                 float* const* outputPlanar,
                 std::size_t outputFrameCapacity,
                 std::size_t* inputFramesConsumed,
                 std::size_t* outputFramesProduced) noexcept;

    std::uint32_t ChannelCount() const noexcept;
    double InputSampleRate() const noexcept;
    double OutputSampleRate() const noexcept;
    std::uint64_t OutputFramesProduced() const noexcept;
    bool IsDrained() const noexcept;

private:
    bool initialized_ = false;
    bool failed_ = false;
    bool identity_ = false;
    bool inputEnded_ = false;
    bool tailPadded_ = false;
    bool finished_ = false;
    std::uint32_t channelCount_ = 0;
    double inputSampleRate_ = 0.0;
    double outputSampleRate_ = 0.0;
    double step_ = 0.0;
    std::size_t phaseCount_ = 0;
    std::size_t tapsPerPhase_ = 0;
    std::int64_t windowBase_ = 0;
    std::int64_t bufferBaseFrame_ = 0;
    std::int64_t realFramesIn_ = 0;
    std::int64_t outputPosition_ = 0;
    std::size_t bufferOffsetFrames_ = 0;
    std::vector<float> table_;
    std::vector<std::vector<float>> buffers_;
};

}  // namespace catb::aac::recovered

#endif
