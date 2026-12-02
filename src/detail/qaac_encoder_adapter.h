#ifndef CATB_AAC_RECOVERED_QAAC_ENCODER_ADAPTER_H
#define CATB_AAC_RECOVERED_QAAC_ENCODER_ADAPTER_H

#include "iencoder.h"
#include "aac_lpcm_packet_pump.h"

#include <memory>
#include <vector>

namespace catb::aac::recovered {

struct QaacAacLcStateSeed {
    std::int32_t sourceSampleRate;
    std::uint32_t channelCount;
    std::uint32_t rawArgument7;
    std::uint64_t modelOptions;
    std::uint32_t bitstreamField124;
    std::uint16_t outerWord114;
    AacAuxiliaryNumericalPolicy auxiliaryNumericalPolicy =
        AacAuxiliaryNumericalPolicy::NativeProfile;
    std::int32_t tvbrSampleRateHint = 0;
    const AnalysisPowerAlignment* analysisPowerAlignments = nullptr;
    std::uint32_t analysisPowerAlignmentCount = 0;
};

class RecoveredAacEncoder final : public IEncoder, public IEncoderStat {
public:
    RecoveredAacEncoder(
        OwnedAacEncoderState* ownedState,
        const AacFrameEncodingOptions& options,
        const AacEncoderHostErrors& errors,
        bool padFinalFrameWithSilence = true,
        double expectedSourceSampleRate = 0.0);
    // Uses native factory-derived stereo/TNS defaults after rate selection.
    static std::unique_ptr<RecoveredAacEncoder> CreateFromQaacLpcmOptions(
        const QaacAacLcStateSeed& stateSeed,
        std::uint32_t layoutWord0c,
        std::int32_t qaacMethod,
        double value,
        std::uint32_t codecQualityOption,
        const AacFrameEncodingOptions& frameOptions,
        const AacEncoderHostErrors& errors,
        void** error,
        bool padFinalFrameWithSilence = true);
    static std::unique_ptr<RecoveredAacEncoder> CreateFromQaacLpcmOptions(
        const QaacAacLcStateSeed& stateSeed,
        std::uint32_t layoutWord0c,
        bool requestTnsChannel0,
        bool requestTnsChannel1,
        std::int32_t qaacMethod,
        double value,
        std::uint32_t codecQualityOption,
        const AacFrameEncodingOptions& frameOptions,
        const AacEncoderHostErrors& errors,
        void** error,
        bool padFinalFrameWithSilence = true);
    static std::unique_ptr<RecoveredAacEncoder> CreateDefaultAacLcTvbrFromQaacLpcm(
        const QaacAacLcStateSeed& stateSeed,
        std::uint32_t layoutWord0c,
        bool requestTnsChannel0,
        bool requestTnsChannel1,
        const AacFrameEncodingOptions& frameOptions,
        const AacEncoderHostErrors& errors,
        void** error,
        bool padFinalFrameWithSilence = true);
    static std::unique_ptr<RecoveredAacEncoder> CreateFromQaacOptions(
        const BitstreamEncoderLayout& layout,
        AacEncoderStateParameters parameters,
        AacBitRateControlMode mode,
        double value,
        std::uint32_t codecQualityOption,
        const AacFrameEncodingOptions& frameOptions,
        const AacEncoderHostErrors& errors,
        void** error,
        bool padFinalFrameWithSilence = true);
    static std::unique_ptr<RecoveredAacEncoder> CreateFromQaacOptions(
        std::uint32_t channelCount,
        std::uint32_t layoutWord0c,
        bool requestTnsChannel0,
        bool requestTnsChannel1,
        AacEncoderStateParameters parameters,
        std::int32_t qaacMethod,
        double value,
        std::uint32_t codecQualityOption,
        const AacFrameEncodingOptions& frameOptions,
        const AacEncoderHostErrors& errors,
        void** error,
        bool padFinalFrameWithSilence = true);
    static std::unique_ptr<RecoveredAacEncoder> CreateFromQaacOptions(
        std::uint32_t channelCount,
        std::uint32_t layoutWord0c,
        bool requestTnsChannel0,
        bool requestTnsChannel1,
        AacEncoderStateParameters parameters,
        AacBitRateControlMode mode,
        double value,
        std::uint32_t codecQualityOption,
        const AacFrameEncodingOptions& frameOptions,
        const AacEncoderHostErrors& errors,
        void** error,
        bool padFinalFrameWithSilence = true);
    static std::unique_ptr<RecoveredAacEncoder> CreateDefaultAacLcTvbr(
        std::uint32_t channelCount,
        std::uint32_t layoutWord0c,
        bool requestTnsChannel0,
        bool requestTnsChannel1,
        AacEncoderStateParameters parameters,
        const AacFrameEncodingOptions& frameOptions,
        const AacEncoderHostErrors& errors,
        void** error,
        bool padFinalFrameWithSilence = true);
    ~RecoveredAacEncoder() override;

    RecoveredAacEncoder(const RecoveredAacEncoder&) = delete;
    RecoveredAacEncoder& operator=(const RecoveredAacEncoder&) = delete;

    // Applies the original QAAC CoreAudioPaddedEncoder host-side LPC padding
    // and packet retention independently of the codec's native EOF draining.
    void EnableQaacSmartPadding(std::uint32_t primingFrames = 2112);
    void setSource(const std::shared_ptr<ISource>& source) override;
    void setSink(const std::shared_ptr<ISink>& sink) override;
    std::uint32_t encodeChunk(std::uint32_t packetLimit) override;
    ISource* src() override;
    const ca::AudioStreamBasicDescription& getInputDescription() const override;
    const ca::AudioStreamBasicDescription& getOutputDescription() const override;

    std::uint64_t samplesRead() const override;
    std::uint64_t samplesWritten() const override;
    std::uint64_t framesWritten() const override;
    double currentBitrate() const override;
    double overallBitrate() const override;
    bool getPacketTableInfo(
        std::uint64_t primingFrames,
        std::uint64_t validFrames,
        ca::AudioFilePacketTableInfo* packetTable) const noexcept;

    std::vector<std::uint8_t> getAudioSpecificConfig() const;
    std::vector<std::uint8_t> getMagicCookie() const;

private:
    static std::unique_ptr<RecoveredAacEncoder> CreateFromQaacOptionsImpl(
        const BitstreamEncoderLayout& layout,
        AacEncoderStateParameters parameters,
        AacBitRateControlMode mode,
        double value,
        std::uint32_t codecQualityOption,
        const AacFrameEncodingOptions& frameOptions,
        const AacEncoderHostErrors& errors,
        void** error,
        bool padFinalFrameWithSilence,
        bool nativeDefaultElementTools);
    struct SmartPaddingState;
    void ExtrapolateQaacStart();
    void ExtrapolateQaacEnd();
    std::size_t ReadQaacSmartPaddingFrames(void* buffer, std::size_t requestedFrames);
    static std::size_t readFrames(
        void* context, void* buffer, std::size_t requestedFrames);
    static bool writePacket(
        void* context,
        const std::uint8_t* packet,
        std::size_t packetBytes,
        std::uint32_t samplesPerPacket,
        bool includesAdtsHeader);

    OwnedAacEncoderState* ownedState_ = nullptr;
    AacLpcmFrameEncoder frameEncoder_;
    AacLpcmPacketPump packetPump_;
    std::shared_ptr<ISource> source_;
    std::shared_ptr<ISink> sink_;
    std::unique_ptr<SmartPaddingState> smartPadding_;
    ca::AudioStreamBasicDescription inputDescription_{};
    ca::AudioStreamBasicDescription outputDescription_{};
    AacFrameEncodingOptions options_{};
    AacEncoderHostErrors errors_{};
    EncoderStat statistics_;
    bool padFinalFrameWithSilence_ = true;
    double expectedSourceSampleRate_ = 0.0;
    bool initialized_ = false;
};

}  // namespace catb::aac::recovered

#endif
