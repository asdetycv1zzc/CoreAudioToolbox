#include "aac_lpcm_packet_pump.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <utility>

namespace catb::aac::recovered {

bool AacLpcmPacketPump::Initialize(
    AacLpcmFrameEncoder* const encoder,
    const AacLpcmInterleavedSampleFormat inputFormat,
    const std::uint32_t bytesPerFrame,
    const std::size_t inputReadFrames,
    const std::uint32_t outputCapacityBytes,
    const bool padFinalFrameWithSilence,
    const AacFrameEncodingOptions& options,
    const AacEncoderHostErrors& errors) noexcept
{
    initialized_ = false;
    encoder_ = nullptr;
    bytesPerFrame_ = 0;
    outputCapacityBytes_ = 0;
    inputReadFrames_ = 0;
    inputEof_ = false;
    finalFrameHandled_ = false;
    packetPending_ = false;
    bufferedInputFrames_ = 0;
    tailPaddingOutputFrames_ = 0;
    pendingPacketBytes_ = 0;
    pendingSamplesPerPacket_ = 0;
    pendingPacketHasAdts_ = false;
    inputBuffer_.clear();
    packetBuffer_.clear();

    if (encoder == nullptr || encoder->ChannelCount() < 1 ||
        encoder->ChannelCount() > 2 || bytesPerFrame == 0 ||
        inputReadFrames == 0 || outputCapacityBytes == 0)
        return false;

    std::uint32_t bytesPerSample = 0;
    switch (inputFormat) {
    case AacLpcmInterleavedSampleFormat::SignedInt16:
        bytesPerSample = sizeof(std::int16_t);
        break;
    case AacLpcmInterleavedSampleFormat::SignedInt32:
    case AacLpcmInterleavedSampleFormat::Float32:
        bytesPerSample = sizeof(std::uint32_t);
        break;
    case AacLpcmInterleavedSampleFormat::Float64:
        bytesPerSample = sizeof(double);
        break;
    default:
        return false;
    }
    if (bytesPerFrame != bytesPerSample * encoder->ChannelCount() ||
        inputReadFrames > std::numeric_limits<std::size_t>::max() /
                              bytesPerFrame)
        return false;

    const double inputRate = encoder->InputSampleRateHz();
    const double outputRate = encoder->OutputSampleRateHz();
    if (!std::isfinite(inputRate) || !std::isfinite(outputRate) ||
        inputRate <= 0.0 || outputRate <= 0.0)
        return false;

    std::vector<std::uint8_t> input;
    std::vector<std::uint8_t> packet;
    try {
        input.resize(inputReadFrames * bytesPerFrame);
        packet.resize(outputCapacityBytes);
    } catch (...) {
        return false;
    }

    encoder_ = encoder;
    inputFormat_ = inputFormat;
    bytesPerFrame_ = bytesPerFrame;
    inputReadFrames_ = inputReadFrames;
    outputCapacityBytes_ = outputCapacityBytes;
    padFinalFrameWithSilence_ = padFinalFrameWithSilence;
    options_ = options;
    errors_ = errors;
    inputBuffer_ = std::move(input);
    packetBuffer_ = std::move(packet);
    initialized_ = true;
    return true;
}

bool AacLpcmPacketPump::EncodeChunk(
    const std::uint32_t packetLimit,
    const AacLpcmReadFramesCallback readFrames,
    const AacLpcmWritePacketCallback writePacket,
    void* const callbackContext,
    std::uint32_t* const packetsWritten)
{
    if (packetsWritten == nullptr)
        return false;
    *packetsWritten = 0;
    if (!initialized_ || readFrames == nullptr || writePacket == nullptr)
        return false;

    std::uint32_t written = 0;
    while (written < packetLimit) {
        if (packetPending_) {
            if (!writePacket(callbackContext, packetBuffer_.data(),
                             pendingPacketBytes_, pendingSamplesPerPacket_,
                             pendingPacketHasAdts_)) {
                *packetsWritten = written;
                return false;
            }
            packetPending_ = false;
            pendingPacketBytes_ = 0;
            pendingSamplesPerPacket_ = 0;
            pendingPacketHasAdts_ = false;
            ++written;
            continue;
        }

        if (finalFrameHandled_ && encoder_->IsDrained())
            break;

        if (bufferedInputFrames_ == 0 && !inputEof_) {
            const std::size_t read = readFrames(
                callbackContext, inputBuffer_.data(), inputReadFrames_);
            if (read > inputReadFrames_)
                return false;
            bufferedInputFrames_ = read;
            inputEof_ = read == 0;
        }

        if (inputEof_ && bufferedInputFrames_ == 0 &&
            encoder_->ResamplerIsDrained() &&
            encoder_->BufferedOutputFrames() < 1024 && !finalFrameHandled_) {
            if (padFinalFrameWithSilence_) {
                // 3D0940 counts leading alignment in the native total budget;
                // only the remaining codec and FIR delay belongs to EOF.
                const std::size_t nativeTrailingFrames =
                    encoder_->TrailingPaddingFrames();
                std::size_t paddingFrames = 0;
                if (!encoder_->PadFinalBufferedFrameWithSilence(&paddingFrames))
                    return false;
                tailPaddingOutputFrames_ += paddingFrames;
                finalFrameHandled_ = tailPaddingOutputFrames_ >= nativeTrailingFrames;
            } else {
                if (!encoder_->DiscardBufferedSamples())
                    return false;
                finalFrameHandled_ = true;
            }
            continue;
        }

        AacLpcmEncodingStep step;
        const void* const input = bufferedInputFrames_ == 0
            ? nullptr : inputBuffer_.data();
        if (!encoder_->ProcessInterleaved(
                input, inputFormat_, bufferedInputFrames_,
                inputEof_,
                packetBuffer_.data(), outputCapacityBytes_, options_, errors_,
                &step))
            return false;
        if (step.inputFramesConsumed > bufferedInputFrames_ ||
            step.encoding.bytesWritten > outputCapacityBytes_)
            return false;

        if (step.inputFramesConsumed != 0) {
            bufferedInputFrames_ -= step.inputFramesConsumed;
            if (bufferedInputFrames_ != 0) {
                std::memmove(inputBuffer_.data(),
                             inputBuffer_.data() +
                                 step.inputFramesConsumed * bytesPerFrame_,
                             bufferedInputFrames_ * bytesPerFrame_);
            }
        }

        if (step.outputSamplesPerPacket != 0) {
            packetPending_ = true;
            pendingPacketBytes_ = step.encoding.bytesWritten;
            pendingSamplesPerPacket_ = step.outputSamplesPerPacket;
            pendingPacketHasAdts_ = step.outputIncludesAdtsHeader;
            continue;
        }
        if (step.encoding.error != nullptr || step.encoding.status != 0)
            return false;
        if (step.encodeAttempted)
            continue;

        if (inputEof_ && finalFrameHandled_ && encoder_->IsDrained())
            break;
        if (step.inputFramesConsumed == 0 && bufferedInputFrames_ != 0)
            return false;
    }

    *packetsWritten = written;
    return true;
}

bool AacLpcmPacketPump::IsDrained() const noexcept
{
    return initialized_ && inputEof_ && !packetPending_ &&
           bufferedInputFrames_ == 0 && finalFrameHandled_ && encoder_->IsDrained();
}

AacLpcmStreamStatistics AacLpcmPacketPump::Statistics() const noexcept
{
    return encoder_ == nullptr ? AacLpcmStreamStatistics{} :
                                 encoder_->Statistics();
}

}  // namespace catb::aac::recovered
