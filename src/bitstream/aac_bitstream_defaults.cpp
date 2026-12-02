#include "aac_bitstream_defaults.h"

#include "bit_reservoir.h"
#include "bit_stream_operations.h"
#include "channel_elements.h"

namespace catb::aac::recovered {

FrameAssemblyBindings MakeNativeAacFrameAssemblyBindings(
    const FrameAssemblyErrorFactory createError,
    const FrameAssemblyErrorReporter reportError) noexcept
{
    FrameAssemblyBindings bindings{};
    BindRecoveredReservoirOperations(bindings);
    BindRecoveredBitStreamOperations(bindings);
    BindRecoveredChannelElementWriters(bindings);
    bindings.createError = createError;
    bindings.reportError = reportError;
    return bindings;
}

}  // namespace catb::aac::recovered
