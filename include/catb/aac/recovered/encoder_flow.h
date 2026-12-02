#ifndef CATB_AAC_RECOVERED_ENCODER_FLOW_H
#define CATB_AAC_RECOVERED_ENCODER_FLOW_H

#include <cstdint>

namespace catb::aac::recovered {

using EncoderErrorFactory = void* (*)(
    const char* fileName, int line, const char* functionName, const char* format, ...);
using EncoderErrorReporter = void* (*)(
    const char* fileName, int line, const char* functionName, void* error);

struct EncoderFrameBindings {
    EncoderErrorFactory createError;
    EncoderErrorReporter reportError;
    // Cached 7F8940 auxiliary/PAM selector, not the complex FFT backend selector.
    std::int32_t pamCpuSelector = 0;
};

// Status-returning form of the same original wrapper, using the concrete
// selector-zero analysis processor and range updater. No algorithm stage is
// supplied by the caller; the reported original error is returned on failure.
void* ProcessAacFrameSelectorZero(
    void* encoderInstance,
    void* inputBuffer,
    const EncoderFrameBindings& bindings);

// Original 0x1803D3F50: retains the native byte-layout accesses, wrapped frame
// counter, conditional configuration, default input read, and error calls.
// The direct range update uses the owned encoder's 1024-frame, supported-rate,
// positive-target domain documented in bitstream_encoder_state.h.
void EncodeAacFrame(
    void* encoderInstance,
    void* inputBuffer,
    const EncoderFrameBindings& bindings);

// Original 0x1803FF800 ABI as observed by the accepted 0x180400BE0 caller.
// The target's implementation and semantic parameter types remain unproven.
using EntryProcessor = void (*)(
    void* target, int argument2, void* argument3, void* entry,
    int argument5, int argument6, void* subrecord, void* trailingRecord);
void ProcessEntries(
    unsigned char* context,
    unsigned char* entries,
    int mode,
    EntryProcessor processEntry);

}  // namespace catb::aac::recovered

#endif
