#ifndef CATB_AAC_RECOVERED_PAM_RECORDS_H
#define CATB_AAC_RECOVERED_PAM_RECORDS_H

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

inline constexpr std::size_t kPamBandRecordCapacity = 0x78;

struct PamBandRecord {
    std::int32_t sampleStart;
    std::int32_t sampleCount;
    std::uint32_t field08;
    float field0c;
    const float* magnitudeValues;
    const float* productValues;
    float scaleFactor;
    std::uint32_t field24;
};

struct PamBandOffsetTables {
    std::uint32_t sampleStarts[kPamBandRecordCapacity];       // +0x000
    std::int32_t sampleCounts[kPamBandRecordCapacity];        // +0x1e0
    std::uint32_t field08Values[kPamBandRecordCapacity];      // +0x3c0
    float denominators[kPamBandRecordCapacity];              // +0x5a0
    float scaleFactors[kPamBandRecordCapacity];          // +0x780
};

using PamBandField08Builder = std::uint32_t (*)(
    const float* bandMagnitudes, std::int32_t bandSampleCount);

struct PamBandRecordBindings {
    float scaleFactorNumerator;
    PamBandField08Builder buildField08;
};

// Recovered from 0x18041A100. The input arrays and output tables must be valid
// for every accessed entry; activeBandLimit must not exceed the 120-row output
// capacity. The original routine adds no bounds or null checks. Offset-table
// rows after the active prefix are left untouched, while the corresponding
// record rows receive start/count/pointer writes and QWORD clears at +0x08 and
// +0x20. buildField08 supplies the only externally consumed DWORD from its opaque
// helper call. scaleFactorNumerator is the captured value at 0x180635B7C.
std::int32_t BuildPamBandRecords(
    const float* magnitudeValues,
    const float* productValues,
    std::int32_t activeBandLimit,
    const std::int32_t* bandSampleCounts,
    const void* bandField24Values,
    const float* bandDenominators,
    std::int32_t sampleLimit,
    PamBandRecord* records,
    PamBandOffsetTables* offsets,
    const PamBandRecordBindings& bindings) noexcept;

// Recovered from 0x18040A860. DWORD input/output arrays are four-byte aligned.
// signFactors contains signed-byte multipliers, read as raw bytes and sign
// extended. Each product is the low 32 bits of multiplier * scaledValue.
// Complete four-element blocks load all inputs before writing; the scalar tail
// reads one factor/value pair before each write, preserving overlapping planes.
void ApplyPamSignMultipliers(
    const std::uint8_t* signFactors,
    const std::int32_t* scaledValues,
    std::int32_t* samples,
    std::uint32_t count) noexcept;

static_assert(sizeof(PamBandRecord) == 0x28);
static_assert(offsetof(PamBandRecord, field08) == 0x08);
static_assert(offsetof(PamBandRecord, field0c) == 0x0c);
static_assert(offsetof(PamBandRecord, magnitudeValues) == 0x10);
static_assert(offsetof(PamBandRecord, productValues) == 0x18);
static_assert(offsetof(PamBandRecord, scaleFactor) == 0x20);
static_assert(offsetof(PamBandRecord, field24) == 0x24);
static_assert(sizeof(PamBandOffsetTables) == 0x960);
static_assert(offsetof(PamBandOffsetTables, sampleCounts) == 0x1e0);
static_assert(offsetof(PamBandOffsetTables, field08Values) == 0x3c0);
static_assert(offsetof(PamBandOffsetTables, denominators) == 0x5a0);
static_assert(offsetof(PamBandOffsetTables, scaleFactors) == 0x780);

}  // namespace catb::aac::recovered

#endif
