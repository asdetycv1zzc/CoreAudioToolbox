#include "channel_elements.h"

#include "bit_writer.h"
#include "frame_assembly.h"
#include "grouped_spectral.h"
#include "native_tables.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

constexpr char kNativePceSource[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\aacencoderfactory.cpp";
constexpr char kNativeCouplingSource[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\bit_enc.c";

static_assert(sizeof(void*) == 8);
static_assert(sizeof(int) == 4);

template <class T>
T load(const void* object, std::ptrdiff_t offset)
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(object) + offset,
                sizeof(value));
    return value;
}

unsigned char* bytes(void* object, std::ptrdiff_t offset)
{
    return static_cast<unsigned char*>(object) + offset;
}

std::uint32_t difference(int first, int second)
{
    return static_cast<std::uint32_t>(first) - static_cast<std::uint32_t>(second);
}

void* channelAt(void* channels, int index)
{
    return load<void*>(channels, 0x178 + static_cast<std::ptrdiff_t>(index) * 8);
}

void* encodingAt(void* channels, int index)
{
    return load<void*>(channels, 0x2F0 + static_cast<std::ptrdiff_t>(index) * 8);
}

void emit(void* bitStream, std::uint32_t value, int count)
{
    (void)WritePackedBitsWithFeedback(bitStream, value, count);
}

const ChannelElementTableBindings& nativeTables()
{
    static const ChannelElementTableBindings tables = {
        NativeScaleFactorDeltaTables(), NativeSpectralCodeTables(),
    };
    return tables;
}

}  // namespace

void WriteTemporalNoiseShaping(const void* const descriptor, void* const bitStream)
{
    if (descriptor == nullptr || load<std::uint8_t>(descriptor, 0) != 1)
        return;

    const auto* window = static_cast<const unsigned char*>(descriptor) + 0x14;
    int windowCount = load<int>(descriptor, 0x0C);
    int windowIndex = 0;
    while (windowIndex < windowCount) {
        emit(bitStream, load<std::uint32_t>(window, 0), (windowCount == 1) + 1);
        if (load<int>(window, 0) > 0) {
            emit(bitStream, load<int>(window, 4) != 3, 1);
            int filterIndex = 0;
            while (filterIndex < load<int>(window, 0)) {
                const std::ptrdiff_t filter =
                    static_cast<std::ptrdiff_t>(filterIndex) * 0x30;
                std::uint32_t length;
                if (filterIndex == 0) {
                    length = difference(load<int>(window, 0x68),
                                        load<int>(window, filter + 8));
                } else {
                    const std::uint32_t delta = difference(
                        load<int>(window, filter + 0x0C),
                        load<int>(window, filter + 8));
                    const std::uint32_t sign = 0u - (delta >> 31);
                    length = (delta ^ sign) - sign;
                }

                const bool fullWindow = load<int>(descriptor, 0x0C) == 1;
                emit(bitStream, length, fullWindow ? 6 : 4);
                emit(bitStream, load<std::uint32_t>(window, filter + 0x10),
                     fullWindow ? 5 : 3);
                if (load<int>(window, filter + 0x10) > 0) {
                    emit(bitStream, load<std::uint32_t>(window, filter + 0x14), 1);
                    const int order = load<int>(window, filter + 0x10);
                    const bool fourBitResolution = load<int>(window, 4) == 4;
                    int coefficientBits = fourBitResolution ? 3 : 2;
                    const unsigned adjustment = fourBitResolution ? 4 : 2;
                    const unsigned range = fourBitResolution ? 7 : 3;
                    for (int coefficient = 0; coefficient < order; ++coefficient) {
                        const auto raw = load<std::uint16_t>(
                            window, filter + 0x1C +
                                        static_cast<std::ptrdiff_t>(coefficient) * 2);
                        const auto adjusted = static_cast<std::uint16_t>(raw + adjustment);
                        if (adjusted > range) {
                            ++coefficientBits;
                            break;
                        }
                    }
                    emit(bitStream, (fourBitResolution ? 4u : 3u) -
                                        static_cast<unsigned>(coefficientBits), 1);
                    for (int coefficient = 0;
                         coefficient < load<int>(window, filter + 0x10);
                         ++coefficient) {
                        const auto value = load<std::int16_t>(
                            window, filter + 0x1C +
                                        static_cast<std::ptrdiff_t>(coefficient) * 2);
                        emit(bitStream, static_cast<std::uint32_t>(
                                            static_cast<std::int32_t>(value)),
                             coefficientBits);
                    }
                }
                ++filterIndex;
            }
        }
        windowCount = load<int>(descriptor, 0x0C);
        ++windowIndex;
        window += 0xE0;
    }
}

void WriteMidSideMask(const int totalEntries, const int rowStride, const int maxBand,
                      const void* const mask, void* const bitStream,
                      const int firstBand)
{
    bool anyZero = false;
    bool anyOne = false;
    for (std::int64_t row = 0; row < static_cast<std::int64_t>(totalEntries);
         row += static_cast<std::int64_t>(rowStride)) {
        for (std::int64_t band = firstBand; band < maxBand; ++band) {
            const std::uint32_t flag = load<std::uint32_t>(
                mask, static_cast<std::ptrdiff_t>(row + band) * 4);
            if ((flag & 1u) == 0)
                anyZero = true;
            else
                anyOne = true;
        }
    }
    if (!anyOne) {
        emit(bitStream, 0, 2);
    } else if (!anyZero) {
        emit(bitStream, 2, 2);
    } else {
        emit(bitStream, 1, 2);
        for (std::int64_t row = 0; row < static_cast<std::int64_t>(totalEntries);
             row += static_cast<std::int64_t>(rowStride)) {
            for (std::int64_t band = firstBand; band < maxBand; ++band) {
                emit(bitStream, load<std::uint32_t>(
                    mask, static_cast<std::ptrdiff_t>(row + band) * 4) & 1u, 1);
            }
        }
    }
}

void WriteIndividualChannelPayload(
    const int commonWindow, const int channelIndex, const int profile,
    const int legacyMode, void* const channels, void* const bitStream,
    const ChannelElementTableBindings& tables)
{
    emit(bitStream, load<std::uint32_t>(encodingAt(channels, channelIndex), 0x3C8) + 100u, 8);
    if (static_cast<std::uint8_t>(commonWindow) == 0) {
        void* const encoding = encodingAt(channels, channelIndex);
        if (profile == 0x27) {
            emit(bitStream, load<std::uint32_t>(encoding, 0x988), 6);
        } else {
            WriteWindowInformation(channelAt(channels, channelIndex),
                                   bytes(encoding, 0x980), bitStream);
        }
    }
    WriteSectionData(bytes(encodingAt(channels, channelIndex), 0x980), bitStream);
    void* const encoding = encodingAt(channels, channelIndex);
    WriteScaleFactorDeltas(bytes(encoding, 0x980), encoding, bitStream, tables.scaleFactors);
    if (profile != 0x27)
        emit(bitStream, 0, 1);

    const void* const descriptor = load<void*>(channelAt(channels, channelIndex), 0x6078);
    emit(bitStream, descriptor != nullptr && load<std::uint8_t>(descriptor, 0) == 1, 1);
    if (profile == 0x17 && static_cast<std::uint8_t>(legacyMode) == 0) {
        emit(bitStream, 0, 1);
        WriteTemporalNoiseShaping(
            load<void*>(channelAt(channels, channelIndex), 0x6078), bitStream);
    } else {
        WriteTemporalNoiseShaping(
            load<void*>(channelAt(channels, channelIndex), 0x6078), bitStream);
        if (profile != 0x27)
            emit(bitStream, 0, 1);
    }
    void* const records = bytes(channelAt(channels, channelIndex), 0x4420);
    void* const groups = bytes(encodingAt(channels, channelIndex), 0x980);
    int* const samples = load<int*>(channels,
                                   static_cast<std::ptrdiff_t>(channelIndex) * 8);
    ForEachGroupedRecord(records, groups, samples, bitStream, tables.spectral);
}

void WriteSingleChannelElement(
    const int elementTag, const int channelIndex, const int profile,
    const int legacyMode, void* const channels, void* const bitStream,
    const ChannelElementTableBindings& tables)
{
    SetBitWriterValueIfEnabled(bitStream, 0x80);
    if (profile != 0x27) {
        if (profile != 0x17)
            emit(bitStream, 0, 3);
        emit(bitStream, static_cast<std::uint32_t>(elementTag), 4);
    }
    WriteIndividualChannelPayload(0, channelIndex, profile, legacyMode,
                                   channels, bitStream, tables);
}

void WritePairChannelElement(
    const int elementTag, const int firstChannelIndex, const int secondChannelIndex,
    const int commonWindow, const int profile, const int legacyMode,
    void* const channels, void* const bitStream,
    const ChannelElementTableBindings& tables)
{
    const std::uint8_t common = static_cast<std::uint8_t>(commonWindow);
    SetBitWriterValueIfEnabled(bitStream, 0x80);
    if (profile != 0x27) {
        if (profile != 0x17)
            emit(bitStream, 1, 3);
        emit(bitStream, static_cast<std::uint32_t>(elementTag), 4);
        emit(bitStream, common, 1);
    }
    if (common != 0) {
        if (profile == 0x27) {
            emit(bitStream, load<std::uint32_t>(
                channelAt(channels, firstChannelIndex), 0x6064), 6);
        } else {
            WriteWindowInformation(channelAt(channels, firstChannelIndex),
                bytes(encodingAt(channels, firstChannelIndex), 0x980), bitStream);
        }
        void* const channel = channelAt(channels, firstChannelIndex);
        WriteMidSideMask(load<int>(channel, 0x605C), load<int>(channel, 0x6060),
                         load<int>(channel, 0x6064), load<void*>(channel, 0x6068),
                         bitStream, 0);
    }
    WriteIndividualChannelPayload(common, firstChannelIndex, profile, legacyMode,
                                   channels, bitStream, tables);
    SetBitWriterValueIfEnabled(bitStream, 0x80);
    WriteIndividualChannelPayload(common, secondChannelIndex, profile, legacyMode,
                                   channels, bitStream, tables);
}

void WriteLowFrequencyElement(
    const int elementTag, const int channelIndex, const int profile,
    void* const channels, void* const bitStream,
    const ChannelElementTableBindings& tables)
{
    SetBitWriterValueIfEnabled(bitStream, 0x80);
    if (profile != 0x27) {
        if (profile != 0x17)
            emit(bitStream, 3, 3);
        emit(bitStream, static_cast<std::uint32_t>(elementTag), 4);
    }
    WriteIndividualChannelPayload(0, channelIndex, profile, 0,
                                   channels, bitStream, tables);
    AdvanceMaskedState(static_cast<BitWriterState*>(bitStream));
}

void WriteSingleChannelElement(int elementTag, int channelIndex, int profile,
                               int legacyMode, void* channels, void* bitStream)
{
    WriteSingleChannelElement(elementTag, channelIndex, profile, legacyMode,
                               channels, bitStream, nativeTables());
}

void WritePairChannelElement(int elementTag, int firstChannelIndex, int secondChannelIndex,
                             int commonWindow, int profile, int legacyMode,
                             void* channels, void* bitStream)
{
    WritePairChannelElement(elementTag, firstChannelIndex, secondChannelIndex,
                             commonWindow, profile, legacyMode,
                             channels, bitStream, nativeTables());
}

void WriteLowFrequencyElement(int elementTag, int channelIndex, int profile,
                              void* channels, void* bitStream)
{
    WriteLowFrequencyElement(elementTag, channelIndex, profile,
                              channels, bitStream, nativeTables());
}

void* WriteCouplingElement(
    void* const element, const int channelIndex, void* const channels,
    void* const bitStream, const FrameAssemblyErrorFactory createError)
{
    const bool independent = load<std::int32_t>(element, 0x1c) != 0;
    const int coupledCount = load<std::int32_t>(element, 0x2c);
    const auto* const coupledElements = load<const unsigned char*>(element, 0x30);

    SetBitWriterValueIfEnabled(bitStream, 0x80);
    emit(bitStream, 2, 3);
    emit(bitStream, static_cast<std::uint32_t>(load<std::int32_t>(element, 4)), 4);
    emit(bitStream, independent, 1);
    emit(bitStream, static_cast<std::uint32_t>(coupledCount - 1), 3);

    for (int index = 0; index < coupledCount; ++index) {
        const auto* const entry = coupledElements +
            static_cast<std::ptrdiff_t>(index) * 0x10;
        const auto* const target = load<const unsigned char*>(entry, 8);
        if (load<std::int32_t>(target, 0) == 1) {
            emit(bitStream, 1, 1);
            emit(bitStream, static_cast<std::uint32_t>(
                                load<std::int32_t>(target, 4)), 4);
            emit(bitStream, 1, 1);
            emit(bitStream, 1, 1);
        } else {
            emit(bitStream, 0, 1);
            emit(bitStream, static_cast<std::uint32_t>(
                                load<std::int32_t>(target, 4)), 4);
        }
    }

    emit(bitStream, load<std::int32_t>(element, 0x20) != 0, 1);
    emit(bitStream, load<std::int32_t>(element, 0x24) != 0, 1);
    emit(bitStream, static_cast<std::uint32_t>(
                        load<std::int32_t>(element, 0x28)), 2);

    const auto& tables = nativeTables();
    WriteIndividualChannelPayload(0, channelIndex, 2, 0, channels, bitStream,
                                  tables);

    int gainCount = 0;
    for (int index = 0; index < coupledCount; ++index) {
        const auto* const entry = coupledElements +
            static_cast<std::ptrdiff_t>(index) * 0x10;
        const auto* const target = load<const unsigned char*>(entry, 8);
        const bool paired = load<std::int32_t>(target, 0) == 1;
        int nextGainCount = gainCount + 1;
        if (nextGainCount > 1) {
            if (!independent)
                emit(bitStream, 1, 1);
            WriteScaleFactorDeltaCode(load<std::int32_t>(entry, 0), bitStream,
                                      tables.scaleFactors);
        }

        if (paired) {
            nextGainCount = gainCount + 2;
            if (!independent) {
                const int firstTarget = load<std::int32_t>(target, 8);
                const int secondTarget = load<std::int32_t>(target, 12);
                const int couplingSequence = load<std::int32_t>(
                    channelAt(channels, channelIndex), 0x56e8);
                if (load<std::int32_t>(channelAt(channels, firstTarget), 0x56e8) !=
                        couplingSequence ||
                    load<std::int32_t>(channelAt(channels, secondTarget), 0x56e8) !=
                        couplingSequence) {
                    return createError(
                        kNativeCouplingSource, 0x33e, nullptr,
                        "dependent coupling channel has blocktype different from target");
                }
                emit(bitStream, 1, 1);
            }
            WriteScaleFactorDeltaCode(load<std::int32_t>(entry, 4), bitStream,
                                      tables.scaleFactors);
        }
        gainCount = nextGainCount;
    }

    AdvanceMaskedState(static_cast<BitWriterState*>(bitStream));
    return nullptr;
}

void* WriteProgramConfigElement(
    void* const codecEncoder, void* const hostField, void* const bitStream,
    const FrameAssemblyErrorFactory createError)
{
    (void)codecEncoder;
    if (hostField == nullptr)
        return createError(kNativePceSource, 0x9f8, nullptr,
                           "invalid PCE host data");

    const auto count = [&](const std::size_t offset) {
        return load<std::int32_t>(hostField, static_cast<std::ptrdiff_t>(offset));
    };
    const int frontCount = count(offsetof(ProgramConfigElementData, frontChannelCount));
    const int sideCount = count(offsetof(ProgramConfigElementData, sideChannelCount));
    const int backCount = count(offsetof(ProgramConfigElementData, backChannelCount));
    const int lfeCount = count(offsetof(ProgramConfigElementData, lfeChannelCount));
    const int associatedCount = count(
        offsetof(ProgramConfigElementData, associatedDataCount));
    const int commentCount = count(offsetof(ProgramConfigElementData, commentByteCount));
    if (frontCount < 0 || frontCount > 16 || sideCount < 0 || sideCount > 16 ||
        backCount < 0 || backCount > 16 || lfeCount < 0 || lfeCount > 16 ||
        associatedCount < 0 || associatedCount > 16 || commentCount < 0 ||
        commentCount > 255) {
        return createError(kNativePceSource, 0x9f8, nullptr,
                          "invalid PCE host data");
    }

    const std::uint32_t variableEntries =
        static_cast<std::uint32_t>(associatedCount) * 4u +
        static_cast<std::uint32_t>(lfeCount) * 4u +
        static_cast<std::uint32_t>(commentCount) * 8u +
        static_cast<std::uint32_t>(frontCount + sideCount + backCount) * 5u;
    SetBitWriterValueIfEnabled(bitStream,
                               (variableEntries + 0x31u) & 0xfffffff8u);

    emit(bitStream, static_cast<std::uint32_t>(count(
                        offsetof(ProgramConfigElementData, elementInstanceTag))), 4);
    emit(bitStream, static_cast<std::uint32_t>(count(
                        offsetof(ProgramConfigElementData, objectType))), 2);
    const int sampleRate = count(offsetof(ProgramConfigElementData, sampleRateHz));
    constexpr int sampleRates[12] = {
        96000, 88200, 64000, 48000, 44100, 32000,
        24000, 22050, 16000, 12000, 11025, 8000};
    int sampleRateIndex = 15;
    for (int index = 0; index < 12; ++index) {
        if (sampleRate == sampleRates[index]) {
            sampleRateIndex = index;
            break;
        }
    }
    emit(bitStream, static_cast<std::uint32_t>(sampleRateIndex), 4);
    emit(bitStream, static_cast<std::uint32_t>(frontCount), 4);
    emit(bitStream, static_cast<std::uint32_t>(sideCount), 4);
    emit(bitStream, static_cast<std::uint32_t>(backCount), 4);
    emit(bitStream, static_cast<std::uint32_t>(lfeCount), 2);
    emit(bitStream, static_cast<std::uint32_t>(associatedCount), 3);
    emit(bitStream, 0, 4);
    emit(bitStream, 0, 1);
    emit(bitStream, 0, 1);
    emit(bitStream, 0, 1);

    const auto writeChannelGroup = [&](const int groupCount,
                                       const std::size_t flagsOffset,
                                       const std::size_t tagsOffset,
                                       const bool hasCpeFlag) {
        for (int index = 0; index < groupCount; ++index) {
            if (hasCpeFlag) {
                emit(bitStream, static_cast<std::uint32_t>(load<std::int32_t>(
                                    hostField, static_cast<std::ptrdiff_t>(
                                        flagsOffset + static_cast<std::size_t>(index) * 4))), 1);
            }
            emit(bitStream, static_cast<std::uint32_t>(load<std::int32_t>(
                                hostField, static_cast<std::ptrdiff_t>(
                                    tagsOffset + static_cast<std::size_t>(index) * 4))), 4);
        }
    };
    writeChannelGroup(frontCount,
        offsetof(ProgramConfigElementData, frontIsCpe),
        offsetof(ProgramConfigElementData, frontTagSelect), true);
    writeChannelGroup(sideCount,
        offsetof(ProgramConfigElementData, sideIsCpe),
        offsetof(ProgramConfigElementData, sideTagSelect), true);
    writeChannelGroup(backCount,
        offsetof(ProgramConfigElementData, backIsCpe),
        offsetof(ProgramConfigElementData, backTagSelect), true);
    writeChannelGroup(lfeCount, 0,
        offsetof(ProgramConfigElementData, lfeTagSelect), false);
    writeChannelGroup(associatedCount, 0,
        offsetof(ProgramConfigElementData, associatedDataTagSelect), false);

    auto* const writer = static_cast<BitWriterState*>(bitStream);
    const int remainder = writer->bitPosition & 7;
    if (remainder != 0)
        emit(bitStream, 0, 8 - remainder);
    emit(bitStream, static_cast<std::uint32_t>(commentCount), 8);
    const auto* const commentBytes = static_cast<const std::uint8_t*>(hostField) +
        offsetof(ProgramConfigElementData, commentBytes);
    for (int index = 0; index < commentCount; ++index)
        emit(bitStream, commentBytes[index], 8);

    if (writer->feedbackRemaining != 0)
        return createError(kNativePceSource, 0x9f8, nullptr,
                           "bitsToCheck != 0");
    return nullptr;
}

bool IsLegacyHostBundleForPce()
{
    return false;
}

void BindRecoveredChannelElementWriters(FrameAssemblyBindings& bindings)
{
    bindings.writeSingleChannelElement = &WriteSingleChannelElement;
    bindings.writePairChannelElement = &WritePairChannelElement;
    bindings.writeCouplingElement = &WriteCouplingElement;
    bindings.writeDataStreamElement = &WriteLowFrequencyElement;
    bindings.setValueIfEnabled = &SetBitWriterValueIfEnabled;
    bindings.isLegacyHostBundle = &IsLegacyHostBundleForPce;
    bindings.writeHostDataStreamElement = &WriteProgramConfigElement;
}

}  // namespace catb::aac::recovered
