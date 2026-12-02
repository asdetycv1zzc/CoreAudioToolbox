#ifndef CATB_AAC_RECOVERED_AAC_LPCM_PACKET_PUMP_H
#define CATB_AAC_RECOVERED_AAC_LPCM_PACKET_PUMP_H

#include "aac_lpcm_frame_encoder.h"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace catb::aac::recovered {

using AacLpcmReadFramesCallback = std::size_t (*)(
    void* context, void* interleavedBuffer, std::size_t requestedFrames);
using AacLpcmWritePacketCallback = bool (*)(
    void* context,
    const std::uint8_t* packet,
    std::size_t packetBytes,
    std::uint32_t samplesPerPacket,
    bool includesAdtsHeader);

// Pulls interleaved LPCM, encodes one access unit at a time and preserves an
// encoded packet when the sink callback asks the caller to retry.
class AacLpcmPacketPump {
public:
    bool Initialize(
        AacLpcmFrameEncoder* encoder,
        AacLpcmInterleavedSampleFormat inputFormat,
        std::uint32_t bytesPerFrame,
        std::size_t inputReadFrames,
        std::uint32_t outputCapacityBytes,
        bool padFinalFrameWithSilence,
        const AacFrameEncodingOptions& options,
        const AacEncoderHostErrors& errors) noexcept;

    bool EncodeChunk(
        std::uint32_t packetLimit,
        AacLpcmReadFramesCallback readFrames,
        AacLpcmWritePacketCallback writePacket,
        void* callbackContext,
        std::uint32_t* packetsWritten);

    bool IsDrained() const noexcept;
    AacLpcmStreamStatistics Statistics() const noexcept;

private:
    AacLpcmFrameEncoder* encoder_ = nullptr;
    AacLpcmInterleavedSampleFormat inputFormat_ =
        AacLpcmInterleavedSampleFormat::SignedInt16;
    std::uint32_t bytesPerFrame_ = 0;
    std::uint32_t outputCapacityBytes_ = 0;
    std::size_t inputReadFrames_ = 0;
    bool padFinalFrameWithSilence_ = false;
    bool initialized_ = false;
    bool inputEof_ = false;
    bool finalFrameHandled_ = false;
    bool packetPending_ = false;
    std::size_t bufferedInputFrames_ = 0;
    std::size_t tailPaddingOutputFrames_ = 0;
    std::size_t pendingPacketBytes_ = 0;
    std::uint32_t pendingSamplesPerPacket_ = 0;
    bool pendingPacketHasAdts_ = false;
    AacFrameEncodingOptions options_{};
    AacEncoderHostErrors errors_{};
    std::vector<std::uint8_t> inputBuffer_;
    std::vector<std::uint8_t> packetBuffer_;
};

}  // namespace catb::aac::recovered

#endif
