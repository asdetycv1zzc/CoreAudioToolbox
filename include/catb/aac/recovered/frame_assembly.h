#ifndef CATB_AAC_RECOVERED_FRAME_ASSEMBLY_H
#define CATB_AAC_RECOVERED_FRAME_ASSEMBLY_H

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

using FrameAssemblyErrorFactory = void* (*)(
    const char* fileName, int line, const char* functionName,
    const char* format, ...);
using FrameAssemblyErrorReporter = void* (*)(
    const char* fileName, int line, const char* functionName, void* error);

// Native PCE host record consumed by FUN_1803DD090. Counts and arrays retain
// the offsets and widths of the encoder's original host-owned structure. A PCE
// callback receives a pointer to this record through the instance +0xB0 field.
struct ProgramConfigElementData {
    std::int32_t elementInstanceTag;
    std::int32_t objectType;
    std::int32_t sampleRateHz;
    std::int32_t frontChannelCount;
    std::int32_t frontIsCpe[16];
    std::int32_t frontTagSelect[16];
    std::int32_t sideChannelCount;
    std::int32_t sideIsCpe[16];
    std::int32_t sideTagSelect[16];
    std::int32_t backChannelCount;
    std::int32_t backIsCpe[16];
    std::int32_t backTagSelect[16];
    std::int32_t lfeChannelCount;
    std::int32_t lfeIsPresent[16];
    std::int32_t lfeTagSelect[16];
    std::int32_t associatedDataCount;
    std::int32_t associatedDataIsPresent[16];
    std::int32_t associatedDataTagSelect[16];
    std::int32_t validCcCount;
    std::int32_t ccIsIndependent[16];
    std::int32_t ccTagSelect[16];
    std::int32_t reserved[9];
    std::int32_t commentByteCount;
    std::uint8_t commentBytes[255];
};
static_assert(offsetof(ProgramConfigElementData, frontChannelCount) == 0x0c);
static_assert(offsetof(ProgramConfigElementData, frontIsCpe) == 0x10);
static_assert(offsetof(ProgramConfigElementData, frontTagSelect) == 0x50);
static_assert(offsetof(ProgramConfigElementData, sideChannelCount) == 0x90);
static_assert(offsetof(ProgramConfigElementData, sideIsCpe) == 0x94);
static_assert(offsetof(ProgramConfigElementData, sideTagSelect) == 0xd4);
static_assert(offsetof(ProgramConfigElementData, backChannelCount) == 0x114);
static_assert(offsetof(ProgramConfigElementData, backIsCpe) == 0x118);
static_assert(offsetof(ProgramConfigElementData, backTagSelect) == 0x158);
static_assert(offsetof(ProgramConfigElementData, lfeChannelCount) == 0x198);
static_assert(offsetof(ProgramConfigElementData, lfeIsPresent) == 0x19c);
static_assert(offsetof(ProgramConfigElementData, lfeTagSelect) == 0x1dc);
static_assert(offsetof(ProgramConfigElementData, associatedDataCount) == 0x21c);
static_assert(offsetof(ProgramConfigElementData, associatedDataIsPresent) == 0x220);
static_assert(offsetof(ProgramConfigElementData, associatedDataTagSelect) == 0x260);
static_assert(offsetof(ProgramConfigElementData, validCcCount) == 0x2a0);
static_assert(offsetof(ProgramConfigElementData, ccIsIndependent) == 0x2a4);
static_assert(offsetof(ProgramConfigElementData, ccTagSelect) == 0x2e4);
static_assert(offsetof(ProgramConfigElementData, reserved) == 0x324);
static_assert(offsetof(ProgramConfigElementData, commentByteCount) == 0x348);
static_assert(offsetof(ProgramConfigElementData, commentBytes) == 0x34c);
static_assert(sizeof(ProgramConfigElementData) == 0x44c);

struct FrameAssemblyBindings {
    // Bound to recovered helpers by BindRecoveredReservoirOperations.
    int (*maximumReservoirBits)(void* encoder);
    int (*channelElementBits)(void* channels);
    int (*reservoirBitsForTarget)(void* reservoir, int targetBits);

    // FUN_1803F3960 is SetValueIfEnabled(obj, value): when obj[0x14] is
    // nonzero it stores value at obj+0x18. The 0x38/0x80 call-site values are
    // not bit counts and this callback must not advance the bitstream.
    void (*setValueIfEnabled)(void* object, unsigned int value);
    int (*bitPosition)(void* bitStream);
    unsigned short (*headerBitPosition)(void* bitStream);
    void (*moveBitPosition)(void* bitStream, int bitDelta);
    void (*writeBits)(void* bitStream, unsigned int value, int bitCount);
    void (*alignElement)(void* bitStream);
    int (*copyPaddingBits)(void* bitStream, void* sourceReader, int bitCount);
    void (*writeReservoirFill)(void* bitStream, int byteCount, int* reservoirFillBits);
    unsigned int (*readBits)(void* bitStream, int bitCount);

    // Element payload writers follow the native element dispatch. The PCE
    // writer operates on the host field at encoderInstance+0xB0; legacy hosts
    // may replace the default PCE callbacks with their native host adapters.
    void (*writeSingleChannelElement)(int elementData, int channelIndex,
                                      int profile, int legacyMode,
                                      void* channels, void* bitStream);
    void (*writePairChannelElement)(int elementData, int firstChannelIndex,
                                    int secondChannelIndex, int commonWindow,
                                    int profile, int legacyMode,
                                    void* channels, void* bitStream);
    void* (*writeCouplingElement)(void* element, int channelIndex,
                                   void* channels, void* bitStream,
                                   FrameAssemblyErrorFactory createError);
    void (*writeDataStreamElement)(int elementData, int channelIndex,
                                  int profile, void* channels, void* bitStream);
    void (*writeLegacyDataStreamElement)(void* encoderElementStorage,
                                         void* elementList, void* bitStream,
                                         int* paddingBits);
    bool (*isLegacyHostBundle)();
    void* (*writeHostDataStreamElement)(void* codecEncoder,
                                        void* hostField, void* bitStream,
                                        FrameAssemblyErrorFactory createError);

    // ADTS header fields and final bit alignment use recovered direct calls.
    FrameAssemblyErrorFactory createError;
    FrameAssemblyErrorReporter reportError;
};

// Recovered from 0x1803DBD70. The assembler dispatches native element types
// 0/1/2/3/5 (SCE/CPE/CCE/LFE/PCE); type 5 uses the host PCE data at +0xB0.
// Type 4 (DSE) follows the native unknown-element error path.
void* AssembleEncodedFrame(
    void* encoderInstance,
    std::uint32_t* outByteCount,
    std::uint8_t* outBuffer,
    const FrameAssemblyBindings& bindings);

}  // namespace catb::aac::recovered

#endif
