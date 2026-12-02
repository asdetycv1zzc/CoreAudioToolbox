#ifndef CATB_AAC_RECOVERED_CHANNEL_ELEMENTS_H
#define CATB_AAC_RECOVERED_CHANNEL_ELEMENTS_H

#include "channel_syntax.h"
#include "frame_assembly.h"
#include "spectral_codes.h"

namespace catb::aac::recovered {

struct FrameAssemblyBindings;

struct ChannelElementTableBindings {
    ScaleFactorDeltaTableBindings scaleFactors;
    SpectralCodeTableBindings spectral;
};

// Original 0x1803ECFF0. Serializes the enabled TNS descriptor at its observed
// field offsets; signed 16-bit coefficients retain the original compression
// selection and emission order. This does not compute TNS analysis coefficients.
void WriteTemporalNoiseShaping(const void* descriptor, void* bitStream);

// Original 0x1803EC860. Writes no/all/per-band mid-side mask syntax from the
// low bits of the original DWORD mask rows. rowStride must progress the loop.
void WriteMidSideMask(int totalEntries, int rowStride, int maxBand,
                      const void* mask, void* bitStream, int firstBand);

// Original 0x1803E5760. channels contains sample targets at +0, channel-state
// pointers at +0x178 and encoding-record pointers at +0x2F0, all indexed by
// signed channelIndex. The pointed-to objects must have the observed layouts.
// Every reached table index and bitstream write must refer to valid storage.
void WriteIndividualChannelPayload(
    int commonWindow, int channelIndex, int profile, int legacyMode,
    void* channels, void* bitStream, const ChannelElementTableBindings& tables);

// Original SCE / CPE / LFE and CCE entries. Profile values retain their raw
// 0x17/0x27 branches. The outer assembler separately handles native PCE output.
void WriteSingleChannelElement(
    int elementTag, int channelIndex, int profile, int legacyMode,
    void* channels, void* bitStream, const ChannelElementTableBindings& tables);
void WritePairChannelElement(
    int elementTag, int firstChannelIndex, int secondChannelIndex,
    int commonWindow, int profile, int legacyMode, void* channels,
    void* bitStream, const ChannelElementTableBindings& tables);
void WriteLowFrequencyElement(
    int elementTag, int channelIndex, int profile, void* channels,
    void* bitStream, const ChannelElementTableBindings& tables);
void* WriteCouplingElement(
    void* element, int channelIndex, void* channels, void* bitStream,
    FrameAssemblyErrorFactory createError);

// Default overloads bind the captured spectral and scale-factor tables. The
// captured scale-factor length window supports signed delta indices -60..60;
// it does not establish every encoder input or runtime table replacement.
void WriteSingleChannelElement(
    int elementTag, int channelIndex, int profile, int legacyMode,
    void* channels, void* bitStream);
void WritePairChannelElement(
    int elementTag, int firstChannelIndex, int secondChannelIndex,
    int commonWindow, int profile, int legacyMode, void* channels,
    void* bitStream);
void WriteLowFrequencyElement(
    int elementTag, int channelIndex, int profile, void* channels,
    void* bitStream);

// Installs the recovered SCE/CPE/LFE/CCE writers, native PCE writer and feedback
// setter into an existing outer-frame binding set. Legacy-host PCE support may
// override the host selector and legacy writer.
void BindRecoveredChannelElementWriters(FrameAssemblyBindings& bindings);

}  // namespace catb::aac::recovered

#endif
