#include "frame_assembly.h"

#include "adts_header.h"
#include "bit_writer.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

struct ElementLayout {
    std::int32_t field_00;
    std::int32_t field_04;
};

struct ElementListLayout {
    std::uint8_t reserved_00[0x08];
    std::int32_t count;
    std::int32_t field_0C;
    ElementLayout** items;
};

struct ChannelWindowLayout {
    std::uint8_t reserved_0000[0x6080];
    std::uint8_t field_6080;
};

struct ChannelsLayout {
    std::uint8_t reserved_000[0xC0];
    std::int32_t field_0C0;
    std::uint8_t reserved_0C4[0x278];
    std::uint8_t field_33C;
};

struct ReservoirLayout {
    std::uint8_t reserved_00[0x30];
    std::int32_t field_30;
};

struct EncoderLayout {
    std::int32_t field_000;
    std::uint8_t reserved_004[0x04];
    std::int32_t field_008;
    std::uint8_t reserved_00C[0x04];
    ElementListLayout elementList;
    std::uint8_t reserved_028[0x334];
    std::int32_t field_35C;
    std::int16_t field_360;
    std::uint8_t reserved_362[0x5E];
    std::int32_t field_3C0;
    std::uint8_t reserved_3C4[0x04];
    std::int32_t field_3C8;
    std::int32_t field_3CC;
    std::int32_t field_3D0;
    std::int32_t field_3D4;
    std::int32_t field_3D8;
    std::uint8_t reserved_3DC[0x20];
    std::int32_t field_3FC;
    std::int32_t field_400;
    std::uint8_t reserved_404[0x5C];
    ReservoirLayout* field_460;
    std::uint8_t reserved_468[0x14];
    std::uint8_t field_47C;
    std::uint8_t field_47D;
    std::uint8_t field_47E;
    std::uint8_t reserved_47F[0x09];
    std::uint8_t field_488;
    std::uint8_t field_489;
    std::uint8_t reserved_48A[0x02];
    std::int32_t field_48C;
    std::uint8_t field_490;
    std::uint8_t field_491;
    std::uint8_t reserved_492[0x02];
    std::int32_t field_494;
    std::int32_t field_498;
    std::int32_t field_49C;
    std::int32_t field_4A0;
    std::uint8_t reserved_4A4[0x04];
    void* field_4A8;
    std::int32_t field_4B0;
    std::uint8_t field_4B4;
};

struct ContextLayout {
    std::uint8_t reserved_000[0x08];
    ChannelsLayout* channels;
    std::uint8_t reserved_010[0x08];
    EncoderLayout* encoder;
    std::uint8_t reserved_020[0x108];
    std::uint32_t field_128;
};

struct SelfLayout {
    void** vtable;
    ContextLayout* context;
    std::uint8_t reserved_010[0xA0];
    void* field_0B0;
};

static_assert(sizeof(void*) == 8, "recovered frame assembly requires x64");
static_assert(sizeof(std::int32_t) == 4);
static_assert(offsetof(ElementListLayout, count) == 0x08);
static_assert(offsetof(ElementListLayout, field_0C) == 0x0C);
static_assert(offsetof(ElementListLayout, items) == 0x10);
static_assert(offsetof(EncoderLayout, elementList) == 0x10);
static_assert(offsetof(EncoderLayout, field_35C) == 0x35C);
static_assert(offsetof(EncoderLayout, field_360) == 0x360);
static_assert(offsetof(EncoderLayout, field_3C0) == 0x3C0);
static_assert(offsetof(EncoderLayout, field_3C8) == 0x3C8);
static_assert(offsetof(EncoderLayout, field_3CC) == 0x3CC);
static_assert(offsetof(EncoderLayout, field_3D0) == 0x3D0);
static_assert(offsetof(EncoderLayout, field_3D4) == 0x3D4);
static_assert(offsetof(EncoderLayout, field_3D8) == 0x3D8);
static_assert(offsetof(EncoderLayout, field_3FC) == 0x3FC);
static_assert(offsetof(EncoderLayout, field_400) == 0x400);
static_assert(offsetof(EncoderLayout, field_460) == 0x460);
static_assert(offsetof(EncoderLayout, field_47C) == 0x47C);
static_assert(offsetof(EncoderLayout, field_47D) == 0x47D);
static_assert(offsetof(EncoderLayout, field_47E) == 0x47E);
static_assert(offsetof(EncoderLayout, field_488) == 0x488);
static_assert(offsetof(EncoderLayout, field_489) == 0x489);
static_assert(offsetof(EncoderLayout, field_48C) == 0x48C);
static_assert(offsetof(EncoderLayout, field_490) == 0x490);
static_assert(offsetof(EncoderLayout, field_491) == 0x491);
static_assert(offsetof(EncoderLayout, field_494) == 0x494);
static_assert(offsetof(EncoderLayout, field_498) == 0x498);
static_assert(offsetof(EncoderLayout, field_49C) == 0x49C);
static_assert(offsetof(EncoderLayout, field_4A0) == 0x4A0);
static_assert(offsetof(EncoderLayout, field_4A8) == 0x4A8);
static_assert(offsetof(EncoderLayout, field_4B0) == 0x4B0);
static_assert(offsetof(ContextLayout, channels) == 0x08);
static_assert(offsetof(ContextLayout, encoder) == 0x18);
static_assert(offsetof(ContextLayout, field_128) == 0x128);
static_assert(offsetof(SelfLayout, context) == 0x08);
static_assert(offsetof(SelfLayout, field_0B0) == 0xB0);
static_assert(offsetof(ChannelsLayout, field_0C0) == 0xC0);
static_assert(offsetof(ChannelsLayout, field_33C) == 0x33C);
static_assert(offsetof(ChannelWindowLayout, field_6080) == 0x6080);

constexpr char kSourceFile[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\aacencoderfactory.cpp";

std::int32_t signedFromBits(const std::uint32_t bits)
{
    return static_cast<std::int32_t>(bits <= 0x7FFFFFFFu
        ? static_cast<std::int64_t>(bits)
        : static_cast<std::int64_t>(bits) - 0x100000000LL);
}

std::int32_t add32(const std::int32_t left, const std::int32_t right)
{
    return signedFromBits(static_cast<std::uint32_t>(left) +
                          static_cast<std::uint32_t>(right));
}

std::int32_t sub32(const std::int32_t left, const std::int32_t right)
{
    return signedFromBits(static_cast<std::uint32_t>(left) -
                          static_cast<std::uint32_t>(right));
}

std::int32_t arithmeticShiftRight3(const std::int32_t value)
{
    if (value >= 0)
        return value / 8;
    return static_cast<std::int32_t>(-
        ((-static_cast<std::int64_t>(value) + 7) / 8));
}

template <typename T>
T load(const void* const base, const std::size_t offset = 0)
{
    T value;
    std::memcpy(&value, static_cast<const std::uint8_t*>(base) + offset,
                sizeof(value));
    return value;
}

template <typename T>
void store(void* const base, const std::size_t offset, const T value)
{
    std::memcpy(static_cast<std::uint8_t*>(base) + offset, &value,
                sizeof(value));
}

void* createError(const FrameAssemblyBindings& bindings, const int line,
                  const char* const message)
{
    return bindings.createError(kSourceFile, line, nullptr, message);
}

void* reportError(const FrameAssemblyBindings& bindings, const int line,
                  void* const error)
{
    return bindings.reportError(kSourceFile, line, nullptr, error);
}

std::int32_t countElementBits(void* const self, void* const bitStream,
                              const std::int32_t elementIndex)
{
    // The original slot-30 target is 0x1803D4E70 and returns constant zero.
    (void)self;
    (void)bitStream;
    (void)elementIndex;
    return 0;
}

}  // namespace

void* AssembleEncodedFrame(
    void* const encoderInstance,
    std::uint32_t* const outByteCount,
    std::uint8_t* const outBuffer,
    const FrameAssemblyBindings& bindings)
{
    auto* const self = static_cast<std::uint8_t*>(encoderInstance);
    void* const context = load<void*>(self, 0x08);
    void* const channels = load<void*>(context, 0x08);
    void* const encoder = load<void*>(context, 0x18);
    auto* const windows = static_cast<std::uint8_t*>(channels) + 0x178;
    void* const bitStream = load<void*>(encoder, 0x4A8);
    const std::int32_t headerBits = load<std::uint8_t>(encoder, 0x489) != 0
        ? 0x48 : 0x38;

    *outByteCount = 0;

    if (load<std::uint8_t>(channels, 0x33C) == 0)
        return nullptr;

    const std::int32_t elementCount = load<std::int32_t>(encoder, 0x18);
    void** const elements = load<void**>(encoder, 0x20);
    if (elementCount > 0 && elements == nullptr)
        return createError(bindings, 0x15C, "null AAC element list");

    if (load<std::int32_t>(encoder, 0x35C) !=
        load<std::int32_t>(channels, 0x0C0)) {
        return createError(bindings, 0xA5, "wrong no of channels");
    }

    if (load<std::int32_t>(encoder, 0x49C) == 0) {
        if (load<std::int16_t>(encoder, 0x360) == 0) {
            const std::int32_t size = bindings.maximumReservoirBits(encoder);
            const std::int32_t channelCount = load<std::int32_t>(encoder, 0x35C);
            const std::int32_t divisor = signedFromBits(
                static_cast<std::uint32_t>(channelCount) << 5);
            store(encoder, 0x494, size / divisor);
        } else {
            store(encoder, 0x494, std::int32_t{0x7FF});
        }
    }

    store(encoder, 0x3CC, bindings.channelElementBits(channels));

    if (load<std::int16_t>(encoder, 0x360) == 0) {
        void* const reservoir = load<void*>(encoder, 0x460);
        const std::int32_t target = sub32(
            load<std::int32_t>(encoder, 0x3C8),
            load<std::int32_t>(encoder, 0x3CC));
        store(encoder, 0x3D0,
              bindings.reservoirBitsForTarget(reservoir, target));
    }

    if (load<std::uint8_t>(encoder, 0x488) != 0 &&
        load<std::int32_t>(encoder, 0x49C) == 0 &&
        load<std::uint8_t>(encoder, 0x47C) != 0) {
        store(encoder, 0x498, bindings.bitPosition(bitStream));
        bindings.setValueIfEnabled(bitStream, 0x38);
        const unsigned short headerPosition = bindings.headerBitPosition(bitStream);
        void* const error = WriteAdtsHeader(
            bitStream, 0, load<std::uint32_t>(encoder, 0x48C),
            load<std::uint32_t>(encoder, 0x494),
            load<std::uint32_t>(encoder, 0x4A0),
            load<std::uint32_t>(encoder, 0x1C),
            load<std::uint32_t>(encoder, 0x008),
            load<std::uint8_t>(encoder, 0x489) != 0,
            static_cast<unsigned int>(headerPosition),
            load<std::uint8_t>(encoder, 0x490) != 0,
            load<std::uint8_t>(encoder, 0x491) != 0,
            false, false, nullptr, bindings.createError);
        if (error != nullptr)
            return reportError(bindings, 0xE1, error);
        (void)headerPosition;
    }

    const std::int32_t startBits = bindings.bitPosition(bitStream);
    if (load<std::int32_t>(encoder, 0x000) != 3)
        return createError(bindings, 0x16B, "wrong AAC stream type");

    std::int32_t paddingBits = 0;
    std::int32_t channelIndex = 0;
    std::uint64_t windowIndex = 0;
    std::int32_t elementIndex = 0;
    std::int32_t countedBits = 0;
    std::int32_t alignBits = 0;
    for (std::int32_t i = 0; i < elementCount; ++i) {
        void* const element = elements[i];
        if (element == nullptr)
            return createError(bindings, 0x15C, "null AAC element");
        const std::int32_t type = load<std::int32_t>(element, 0x00);
        switch (type) {
        case 0: {
            bindings.writeSingleChannelElement(
                load<std::int32_t>(element, 0x04), channelIndex,
                load<std::int32_t>(encoder, 0x4B0),
                load<std::uint8_t>(encoder, 0x4B4), channels, bitStream);
            if (load<std::int32_t>(encoder, 0x4B0) != 0x27) {
                countedBits = add32(countedBits,
                    countElementBits(encoderInstance, bitStream, elementIndex));
            }
            bindings.alignElement(bitStream);
            channelIndex = add32(channelIndex, 1);
            ++windowIndex;
            ++elementIndex;
            break;
        }
        case 1: {
            auto* const firstWindow = load<std::uint8_t*>(
                windows, static_cast<std::size_t>(windowIndex * 8));
            auto* const secondWindow = load<std::uint8_t*>(
                windows, static_cast<std::size_t>((windowIndex + 1) * 8));
            const std::uint8_t commonWindow = load<std::uint8_t>(firstWindow, 0x6080);
            if (commonWindow != load<std::uint8_t>(secondWindow, 0x6080))
                return createError(bindings, 0x142, "commonWindow mismatch");

            bindings.writePairChannelElement(
                load<std::int32_t>(element, 0x04), channelIndex,
                add32(channelIndex, 1), commonWindow,
                load<std::int32_t>(encoder, 0x4B0),
                load<std::uint8_t>(encoder, 0x4B4), channels, bitStream);
            if (load<std::int32_t>(encoder, 0x4B0) != 0x27) {
                countedBits = add32(countedBits,
                    countElementBits(encoderInstance, bitStream, elementIndex));
            }
            bindings.alignElement(bitStream);
            channelIndex = add32(channelIndex, 2);
            windowIndex += 2;
            ++elementIndex;
            break;
        }
        case 2: {
            if (bindings.writeCouplingElement == nullptr)
                return createError(bindings, 0x15C,
                                   "missing AAC coupling-element writer");
            void* const error = bindings.writeCouplingElement(
                element, channelIndex, channels, bitStream, bindings.createError);
            if (error != nullptr)
                return reportError(bindings, 0x12F, error);
            channelIndex = add32(channelIndex, 1);
            ++windowIndex;
            break;
        }
        case 3:
            bindings.writeDataStreamElement(
                load<std::int32_t>(element, 0x04), channelIndex,
                load<std::int32_t>(encoder, 0x4B0), channels, bitStream);
            channelIndex = add32(channelIndex, 1);
            ++windowIndex;
            break;
        case 5:
            if ((load<std::uint8_t>(encoder, 0x47D) != 0 ||
                 load<std::uint8_t>(encoder, 0x488) != 0) &&
                load<std::uint8_t>(encoder, 0x47E) == 0) {
                if (bindings.isLegacyHostBundle == nullptr)
                    return createError(bindings, 0x15C,
                                       "missing AAC PCE host selector");
                const bool legacyHost = bindings.isLegacyHostBundle();
                void* const elementStream = load<void*>(encoder, 0x4A8);
                if (legacyHost) {
                    if (bindings.writeLegacyDataStreamElement == nullptr)
                        return createError(bindings, 0x15C,
                                           "missing legacy AAC PCE writer");
                    bindings.writeLegacyDataStreamElement(
                        static_cast<std::uint8_t*>(encoder) + 0x28,
                        static_cast<std::uint8_t*>(encoder) + 0x10,
                        elementStream, &paddingBits);
                } else {
                    if (bindings.writeHostDataStreamElement == nullptr)
                        return createError(bindings, 0x15C,
                                           "missing AAC PCE host writer");
                    void* const hostField = load<void*>(encoderInstance, 0xB0);
                    const std::int32_t blockStartBits =
                        bindings.bitPosition(elementStream);
                    bindings.setValueIfEnabled(elementStream, 0x80);
                    bindings.writeBits(elementStream, 5, 3);
                    void* const error = bindings.writeHostDataStreamElement(
                        encoder, hostField, elementStream, bindings.createError);
                    if (error == nullptr) {
                        bindings.alignElement(elementStream);
                        paddingBits = sub32(
                            bindings.bitPosition(elementStream), blockStartBits);
                    } else {
                        (void)reportError(bindings, 0x97F, error);
                    }
                }

                if (load<std::uint8_t>(encoder, 0x47E) == 0 &&
                    load<std::uint8_t>(encoder, 0x47D) != 0) {
                    store(encoder, 0x47E, std::uint8_t{1});
                }
            }
            break;
        default:
            return createError(bindings, 0x15C, "unknown element type");
        }
    }

    if (channelIndex != load<std::int32_t>(encoder, 0x35C))
        return createError(bindings, 0x161, "wrong channelNdx");

    store(encoder, 0x400,
          sub32(load<std::int32_t>(encoder, 0x400), countedBits));

    void* const reservoir = load<void*>(encoder, 0x460);
    if (load<std::int32_t>(reservoir, 0x30) == 0 &&
        load<std::int32_t>(encoder, 0x3D0) > 0) {
        return createError(bindings, 0x170, "wrong on bitReservoir ");
    }

    store(encoder, 0x3D4, std::int32_t{0});

    if (load<std::int32_t>(encoder, 0x4B0) == 0x27) {
        std::int32_t recountedBits = 0;
        std::int32_t recountIndex = 0;
        for (std::int32_t i = 0; i < elementCount; ++i) {
            void* const element = elements[i];
            const std::int32_t type = load<std::int32_t>(element, 0x00);
            if (type == 0 || type == 1) {
                recountedBits = add32(recountedBits,
                    countElementBits(encoderInstance, bitStream, recountIndex));
                ++recountIndex;
            } else if (static_cast<std::uint32_t>(type) - 2u > 1u) {
                return createError(bindings, 0x193, "unknown element type");
            }
        }
        store(encoder, 0x400,
              sub32(load<std::int32_t>(encoder, 0x400), recountedBits));
    }

    const std::int32_t profile = load<std::int32_t>(encoder, 0x4B0);
    const std::int16_t frameMode = load<std::int16_t>(encoder, 0x360);
    if (profile == 0x17 || profile == 0x27) {
        if (frameMode == 0) {
            std::int32_t fillBits = load<std::int32_t>(encoder, 0x3D4);
            bindings.writeReservoirFill(
                bitStream, load<std::int32_t>(encoder, 0x3D0) >> 3, &fillBits);
            store(encoder, 0x3D4, fillBits);
            void* const error = WriteBitstreamAlignmentPadding(encoder, bitStream, bindings.createError);
            if (error != nullptr)
                return reportError(bindings, 0x1E5, error);
        } else {
            alignBits = bindings.bitPosition(bitStream) % 8;
            if (alignBits > 0) {
                alignBits = 8 - alignBits;
                bindings.writeBits(bitStream, 0, alignBits);
            }
        }
    } else if (frameMode == 0) {
        store(encoder, 0x3D4, load<std::int32_t>(encoder, 0x3D0));
        const std::int32_t paddingRemainder = bindings.copyPaddingBits(
            bitStream, nullptr, load<std::int32_t>(encoder, 0x3D0));
        store(encoder, 0x3D4,
              sub32(load<std::int32_t>(encoder, 0x3D4), paddingRemainder));
        bindings.writeBits(bitStream, 7, 3);
        void* const error = WriteBitstreamAlignmentPadding(encoder, bitStream, bindings.createError);
        if (error != nullptr)
            return reportError(bindings, 0x1AF, error);
    } else {
        const auto* const currentContext = static_cast<const std::uint8_t*>(
            load<void*>(encoderInstance, 0x08));
        if (load<std::uint32_t>(currentContext, 0x128) != 0) {
            const std::uint32_t nextBits =
                static_cast<std::uint32_t>(bindings.bitPosition(bitStream)) + 3u;
            const std::uint32_t limit = load<std::uint32_t>(currentContext, 0x128);
            if (nextBits < limit) {
                std::uint32_t gap = limit - nextBits - 7u;
                if (signedFromBits(gap) < 0)
                    gap += ((~gap >> 3) * 8u) + 8u;
                const std::uint32_t bias = signedFromBits(gap) < 0 ? 7u : 0u;
                std::int32_t padBytes = arithmeticShiftRight3(
                    signedFromBits(gap + bias));
                if (padBytes == 0)
                    padBytes = 1;
                const std::int32_t padBits = signedFromBits(
                    static_cast<std::uint32_t>(padBytes) * 8u + 7u);
                store(encoder, 0x3D4,
                      add32(load<std::int32_t>(encoder, 0x3D4), padBits));
                bindings.copyPaddingBits(bitStream, nullptr, padBits);
            }
        }

        bindings.writeBits(bitStream, 7, 3);
        alignBits = bindings.bitPosition(bitStream) % 8;
        if (alignBits > 0) {
            alignBits = 8 - alignBits;
            bindings.writeBits(bitStream, 0, alignBits);
        }
    }

    const std::int32_t totalBits = sub32(
        bindings.bitPosition(bitStream), startBits);
    if (profile == 0x17 && frameMode == 0) {
        const std::int32_t expectedBits = add32(
            add32(add32(load<std::int32_t>(encoder, 0x3D8),
                        load<std::int32_t>(encoder, 0x3C0)),
                  load<std::int32_t>(encoder, 0x3D4)),
            load<std::int32_t>(encoder, 0x3CC));
        if (totalBits != expectedBits)
            return createError(bindings, 0x201,
                               "no of counted and calculated Bits differ");
    } else if (frameMode == 0) {
        const std::int32_t expectedBits = add32(
            add32(add32(sub32(load<std::int32_t>(encoder, 0x3D8),
                              load<std::int32_t>(encoder, 0x400)),
                        load<std::int32_t>(encoder, 0x3CC)),
                  load<std::int32_t>(encoder, 0x3C0)),
            load<std::int32_t>(encoder, 0x3D4));
        if (totalBits != expectedBits)
            return createError(bindings, 0x20F,
                               "no of counted and calculated Bits differ");
    } else {
        const std::int32_t calculatedBits = add32(
            add32(add32(load<std::int32_t>(encoder, 0x3CC),
                        load<std::int32_t>(encoder, 0x3C0)),
                  load<std::int32_t>(encoder, 0x3D4)),
            alignBits);
        if (load<std::int32_t>(encoder, 0x3FC) != 0) {
            if (totalBits != add32(calculatedBits,
                                   load<std::int32_t>(encoder, 0x400))) {
                return createError(bindings, 0x21D,
                                   "no of counted and calculated Bits differ");
            }
        } else if (totalBits != calculatedBits) {
            return createError(bindings, 0x225,
                               "no of counted and calculated Bits differ");
        }
    }

    if (load<std::uint8_t>(encoder, 0x488) != 0 &&
        load<std::uint8_t>(encoder, 0x47C) != 0) {
        store(encoder, 0x49C,
              add32(load<std::int32_t>(encoder, 0x49C), 1));
        if (load<std::int32_t>(encoder, 0x49C) ==
            load<std::int32_t>(encoder, 0x48C)) {
            const std::int32_t blockEndBits = bindings.bitPosition(bitStream);
            const std::int32_t blockBits = sub32(
                blockEndBits, load<std::int32_t>(encoder, 0x498));
            if (blockBits % 8 != 0)
                return createError(bindings, 0x234, "blockSize error");

            const std::int32_t blockBytes = blockBits / 8;
            if (blockBytes > 0x1FFF)
                return createError(bindings, 0x23B,
                                   "too much raw data for ADTS frame");

            const std::int32_t rewindToHeader = signedFromBits(
                (0u - static_cast<std::uint32_t>(blockBytes)) << 3);
            bindings.moveBitPosition(bitStream, rewindToHeader);
            const unsigned short headerPosition =
                bindings.headerBitPosition(bitStream);
            void* const error = WriteAdtsHeader(
                bitStream, static_cast<std::uint32_t>(blockBytes),
                load<std::uint32_t>(encoder, 0x48C),
                load<std::uint32_t>(encoder, 0x494),
                load<std::uint32_t>(encoder, 0x4A0),
                load<std::uint32_t>(encoder, 0x1C),
                load<std::uint32_t>(encoder, 0x008),
                load<std::uint8_t>(encoder, 0x489) != 0,
            static_cast<unsigned int>(headerPosition),
                load<std::uint8_t>(encoder, 0x490) != 0,
                load<std::uint8_t>(encoder, 0x491) != 0,
                false, false, nullptr, bindings.createError);
            if (error != nullptr)
                return reportError(bindings, 0x253, error);

            const std::uint32_t rewindAfterHeader =
                (static_cast<std::uint32_t>(blockBytes) << 3) -
                static_cast<std::uint32_t>(headerBits);
            bindings.moveBitPosition(bitStream,
                                     signedFromBits(rewindAfterHeader));
            store(encoder, 0x49C, std::int32_t{0});
            (void)headerPosition;
        }
    }

    if (load<std::uint8_t>(encoder, 0x488) == 0 ||
        load<std::int32_t>(encoder, 0x49C) == 0) {
        const std::int32_t byteCount = bindings.bitPosition(bitStream) / 8;
        for (std::int64_t i = 0; i < static_cast<std::int64_t>(byteCount); ++i)
            outBuffer[i] = static_cast<std::uint8_t>(bindings.readBits(bitStream, 8));
        *outByteCount = static_cast<std::uint32_t>(byteCount);
    }

    return nullptr;
}

}  // namespace catb::aac::recovered
