#ifndef CATB_AAC_RECOVERED_DETAIL_PAM_STORAGE_H
#define CATB_AAC_RECOVERED_DETAIL_PAM_STORAGE_H

#include "analysis_input.h"
#include "pam_records.h"

#include <cstddef>
#include <cstdint>
#include <new>

namespace catb::aac::recovered {

struct PamSidePayloadRecord;

namespace detail {

struct PamWorkStorage {
    float* samples;
    float* modelSource;
    float** modelRows;
    float spectrum[120];
    float denominators[120];
    float metrics[120];
    unsigned char enabled[4];
    std::int32_t shape;
    std::int32_t sequence;
    std::int32_t sampleCount;
    std::int32_t bandCount;
    std::int32_t rowStride;
    std::int32_t activeColumns;
    std::int32_t rowCount;
    std::int32_t repeats[8];
    std::int32_t sampleCounts[120];
    std::int32_t sampleOffsets[121];
    unsigned char padding9bc[4];
    float** transformInputs;
    float** segmentInputs;
    unsigned char inputFlags[4];
    std::int32_t bandFlags[120];
    unsigned char paddingbb4[4];
    void* toolState;
    void* metadata;
    void* auxiliary;
};

static_assert(offsetof(PamWorkStorage, spectrum) == 0x18);
static_assert(offsetof(PamWorkStorage, denominators) == 0x1f8);
static_assert(offsetof(PamWorkStorage, metrics) == 0x3d8);
static_assert(offsetof(PamWorkStorage, enabled) == 0x5b8);
static_assert(offsetof(PamWorkStorage, sequence) == 0x5c0);
static_assert(offsetof(PamWorkStorage, repeats) == 0x5d8);
static_assert(offsetof(PamWorkStorage, sampleCounts) == 0x5f8);
static_assert(offsetof(PamWorkStorage, sampleOffsets) == 0x7d8);
static_assert(offsetof(PamWorkStorage, transformInputs) == 0x9c0);
static_assert(offsetof(PamWorkStorage, bandFlags) == 0x9d4);
static_assert(offsetof(PamWorkStorage, metadata) == 0xbc0);
static_assert(sizeof(PamWorkStorage) == 0xbd0);

struct PamStatisticsRow {
    std::int32_t bestSlot;
    std::int32_t field04;
    std::int32_t count;
    std::int32_t value;
    std::int32_t cost;
    std::int32_t slots[12];
};

struct PamStatisticsPair {
    std::int32_t gain;
    std::int32_t bestSlot;
    std::int32_t tableValue;
    std::int32_t bestCost;
};

struct PamStatisticsStorage {
    std::int32_t mode;
    std::int32_t groupSize;
    std::int32_t bandCount;
    std::int32_t divisor;
    std::int32_t recordCount;
    PamStatisticsRow rows[120];
    std::uint32_t totalValue;
    std::uint32_t totalCost;
    std::uint32_t previousTotal;
    std::uint32_t presenceTotal;
    PamStatisticsPair pairs[120];
    std::uint32_t pairPadding;
    const std::int32_t* modeIndexTable;
    const std::int32_t* mode2IndexTable;
};

static_assert(sizeof(PamStatisticsRow) == 0x44);
static_assert(sizeof(PamStatisticsPair) == 0x10);
static_assert(offsetof(PamStatisticsStorage, rows) == 0x14);
static_assert(offsetof(PamStatisticsStorage, modeIndexTable) == 0x2788);
static_assert(sizeof(PamStatisticsStorage) == 0x2798);

struct PamChannelStorage {
    std::int32_t quantized[1024];
    float magnitudes[1024];
    unsigned char signs[1024];
    float products[1024];
    float scaled[1024];
    unsigned char padding4400[0x20];
    PamBandRecord bands[120];
    unsigned char metadata56e0[0x14];
    PamBandOffsetTables bandOffsets;
    unsigned char metadata6054[0x34];
    std::int32_t encodingWords[2];
    std::int32_t bandScales[120];
    std::int32_t specialScales[120];
    std::int32_t anchor;
    std::int32_t field6454;
    std::int32_t initialAnchor;
    std::int32_t maximumAnchor;
    std::int32_t normalizedScales[120];
    std::int32_t specialActive;
    std::int32_t normalizedSpecialScales[120];
    std::int32_t specialCompanion[120];
    unsigned char padding6a04[4];
    PamStatisticsStorage statistics;
    float distortions[120];
    unsigned char searchCache[0xc620 - 0x9380];
};

static_assert(offsetof(PamChannelStorage, magnitudes) == 0x1000);
static_assert(offsetof(PamChannelStorage, signs) == 0x2000);
static_assert(offsetof(PamChannelStorage, products) == 0x2400);
static_assert(offsetof(PamChannelStorage, scaled) == 0x3400);
static_assert(offsetof(PamChannelStorage, bands) == 0x4420);
static_assert(offsetof(PamChannelStorage, bandOffsets) == 0x56f4);
static_assert(offsetof(PamChannelStorage, encodingWords) == 0x6088);
static_assert(offsetof(PamChannelStorage, bandScales) == 0x6090);
static_assert(offsetof(PamChannelStorage, specialScales) == 0x6270);
static_assert(offsetof(PamChannelStorage, anchor) == 0x6450);
static_assert(offsetof(PamChannelStorage, normalizedScales) == 0x6460);
static_assert(offsetof(PamChannelStorage, specialActive) == 0x6640);
static_assert(offsetof(PamChannelStorage, normalizedSpecialScales) == 0x6644);
static_assert(offsetof(PamChannelStorage, specialCompanion) == 0x6824);
static_assert(offsetof(PamChannelStorage, statistics) == 0x6a08);
static_assert(offsetof(PamChannelStorage, distortions) == 0x91a0);
static_assert(offsetof(PamChannelStorage, searchCache) == 0x9380);
static_assert(sizeof(PamChannelStorage) == 0xc620);

struct PamStereoSelectionStorage {
    float initialScale;
    float decisionScale;
    std::int32_t debugMode;
    unsigned char flags[4];
    std::int32_t codes[120];
    std::int32_t iterations;
    unsigned char padding1f4[4];
    void* longContext;
    void* shortContext;
    float* matrices[4];
};

static_assert(offsetof(PamStereoSelectionStorage, codes) == 0x10);
static_assert(offsetof(PamStereoSelectionStorage, iterations) == 0x1f0);
static_assert(offsetof(PamStereoSelectionStorage, longContext) == 0x1f8);
static_assert(offsetof(PamStereoSelectionStorage, shortContext) == 0x200);
static_assert(offsetof(PamStereoSelectionStorage, matrices) == 0x208);
static_assert(sizeof(PamStereoSelectionStorage) == 0x228);

struct PamChannelPairStorage {
    AnalysisInputPair channels;
    std::uint8_t commonWindow;
    std::uint8_t updateCommonWindow;
    std::uint8_t selection;
    std::uint8_t refinement;
    std::uint32_t reserved0c;
    void* state;
};

static_assert(offsetof(PamChannelPairStorage, channels) == 0);
static_assert(offsetof(PamChannelPairStorage, state) == 0x10);
static_assert(sizeof(PamChannelPairStorage) == 0x18);

struct PamPairModelStorage {
    float values[720];
    PamSidePayloadRecord* sides[2];
};

static_assert(offsetof(PamPairModelStorage, sides) == 0xb40);
static_assert(sizeof(PamPairModelStorage) == 0xb50);

inline void BeginPamWorkStorage(void* storage) noexcept
{
    ::new (storage) PamWorkStorage;
}

inline void BeginPamPairModelStorage(void* storage) noexcept
{
    ::new (storage) PamPairModelStorage;
}

}  // namespace detail
}  // namespace catb::aac::recovered

#endif
