#ifndef CATB_AAC_RECOVERED_AAC_BITSTREAM_DEFAULTS_H
#define CATB_AAC_RECOVERED_AAC_BITSTREAM_DEFAULTS_H

#include "frame_assembly.h"

namespace catb::aac::recovered {

// Binds the recovered reservoir, bitstream operations, SCE/CPE/LFE/CCE payload
// writers and native PCE serializer. Legacy-host PCE callbacks remain caller
// replaceable for the corresponding host-specific path.
FrameAssemblyBindings MakeNativeAacFrameAssemblyBindings(
    FrameAssemblyErrorFactory createError,
    FrameAssemblyErrorReporter reportError) noexcept;

}  // namespace catb::aac::recovered

#endif
