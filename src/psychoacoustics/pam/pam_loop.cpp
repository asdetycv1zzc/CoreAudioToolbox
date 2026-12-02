#include "pam_loop.h"

#include "pam_commit.h"
#include "pam_arithmetic.h"
#include "pam_band_statistics.h"
#include "pam_channel_preparation.h"
#include "pam_indexed_scaling.h"
#include "pam_scale_control.h"
#include "pam_records.h"
#include "pam_row_preparation.h"
#include "pam_search_feedback.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include "detail/portable_numeric.h"
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

template<class T> T load(const void* base, std::size_t offset)
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset, sizeof(value));
    return value;
}

template<class T> void store(void* base, std::size_t offset, T value)
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value, sizeof(value));
}

std::int32_t signedBits(std::uint32_t bits)
{
    return bits <= 0x7FFFFFFFu ? static_cast<std::int32_t>(bits)
        : -1 - static_cast<std::int32_t>(~bits);
}
std::int32_t add32(std::int32_t a, std::int32_t b)
{
    return signedBits(static_cast<std::uint32_t>(a) + static_cast<std::uint32_t>(b));
}
std::int32_t sub32(std::int32_t a, std::int32_t b)
{
    return signedBits(static_cast<std::uint32_t>(a) - static_cast<std::uint32_t>(b));
}
std::int32_t mul32(std::int32_t a, std::int32_t b)
{
    return signedBits(static_cast<std::uint32_t>(a) * static_cast<std::uint32_t>(b));
}
std::int32_t scaledInteger(std::int32_t value, float factor)
{
    return detail::TruncateFloatToInt32(
        detail::MultiplyFloat32(static_cast<float>(value), factor));
}
float floatBits(std::uint32_t bits)
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

struct alignas(16) WorkArea {
    std::int32_t group[2];
    std::int32_t available[8];
    std::int32_t order[8];
    std::int32_t items[8];
    std::int32_t bits[8];
    std::int32_t keyCounts[10];
    std::int32_t lineBits[120];
    std::int32_t coupledBits[120];
    std::int32_t mergedBits[120];
    alignas(16) float bitStage[0x1000 / sizeof(float)];
    unsigned char stop[8];
    unsigned char fail[8];
    unsigned char keys[8][120];
};

std::int32_t word(const void* p, std::size_t offset)
{
    return load<std::int32_t>(p, offset);
}

unsigned char* channel(void* owner, std::int32_t index)
{
    return load<unsigned char*>(owner, 0x178 + static_cast<std::size_t>(index) * 8);
}

void repackLineFlags(unsigned char* g, WorkArea& s)
{
    const std::int32_t rows = word(g, 0x56F0);
    if (load<unsigned char>(g, 0x56E0) == 0) {
        const std::int32_t padding = sub32(word(g, 0x6060), word(g, 0x6064));
        std::int32_t destinationOffset = sub32(mul32(rows, word(g, 0x6060)), 1);
        if (rows > 1) {
            std::int64_t destination = destinationOffset;
            std::int64_t source = sub32(mul32(word(g, 0x6064), rows), 1);
            for (std::int32_t row = 1; row < word(g, 0x56F0); ++row) {
                std::int32_t column = 0;
                if (padding > 0) {
                    destinationOffset = sub32(destinationOffset, padding);
                    for (std::int32_t n = 0; n < padding; ++n)
                        s.lineBits[destination--] = 0;
                    column = padding;
                }
                while (column < word(g, 0x6060)) {
                    s.lineBits[destination--] = s.lineBits[source--];
                    column = add32(column, 1);
                    destinationOffset = sub32(destinationOffset, 1);
                }
            }
        }
        std::int64_t destination = destinationOffset;
        for (std::int32_t n = 0; n < padding; ++n)
            s.lineBits[destination--] = 0;
    } else {
        std::uint64_t destination = 0, fromLine = 0, fromCoupled = 0;
        std::int32_t written = 0;
        for (std::int32_t row = 0; row < word(g, 0x56F0); ++row) {
            std::int32_t column = 0;
            while (column < word(g, 0x6064)) {
                const auto* flags = load<const unsigned char*>(g, 0x6068);
                if ((flags[destination * 4] & 0x20u) == 0)
                    s.mergedBits[destination] = s.lineBits[fromLine++];
                else
                    s.mergedBits[destination] = s.coupledBits[fromCoupled++];
                ++destination;
                column = add32(column, 1);
                written = add32(written, 1);
            }
            if (column < word(g, 0x6060)) {
                const std::int32_t padding = sub32(word(g, 0x6060), column);
                written = add32(written, padding);
                for (std::int32_t n = 0; n < padding; ++n)
                    s.mergedBits[destination++] = 0;
            }
        }
        std::memmove(s.lineBits, s.mergedBits,
            static_cast<std::size_t>(static_cast<std::int64_t>(written) * 4));
    }
}

std::uint32_t evaluateChannel(void* owner, std::int32_t index,
                             std::uint32_t commonWord, WorkArea& s,
                             const PamLoopBindings& b)
{
    unsigned char* const g = channel(owner, index);
    if (s.items[index] == 0) {
        std::memset(g + 0x6A08, 0, kPamCommitGroupTableBytes);
        return 0;
    }
    auto* values = reinterpret_cast<std::int32_t*>(g + 0x6460);
    PartitionPamRows(g, reinterpret_cast<const std::int32_t*>(g + 0x6090),
                     s.coupledBits, values);
    (void)FillPamWordsSelectorZero(1, s.lineBits, mul32(word(g, 0x6060), word(g, 0x56F0)));
    AdjustPamValueDifferences(s.keyCounts[index], values, s.lineBits, g,
                              s.keys[index], commonWord, b.logErrorHandler);
    MergeAndPadPamRows(g, s.coupledBits, values, values);
    repackLineFlags(g, s);
    ProcessPamIndexedScales(word(g, 0x6060), word(g, 0x56F0),
        static_cast<std::uint32_t>(word(g, 0x6064)),
        reinterpret_cast<const std::int32_t*>(g + 0x56F4), s.bitStage,
        g + 0x2400, values, s.lineBits);
    DispatchPamScaledBlock(word(g, 0x6450),
        static_cast<std::uint32_t>(word(g, 0x6054)), s.bitStage, g, b.scaledBlock);
    auto* ownerBytes = static_cast<unsigned char*>(owner);
    store(g, 0x9190, ownerBytes + 0x1B8);
    store(g, 0x9198, ownerBytes + 0x28C);
    auto* t = load<std::int32_t*>(owner, static_cast<std::size_t>(index) * 8);
    ApplyPamSignMultipliers(g + 0x2000,
                            reinterpret_cast<const std::int32_t*>(g), t,
                            static_cast<std::uint32_t>(word(g, 0x6054)));
    const auto* special = load<unsigned char>(g, 0x6640) != 0
        ? reinterpret_cast<const std::int32_t*>(g + 0x6644) : nullptr;
    return BuildBandStatisticsAndAccumulateCostTotals(reinterpret_cast<const std::int32_t*>(t),
        values, special, reinterpret_cast<const std::int32_t*>(g + 0x6824),
        word(g, 0x56E8), word(g, 0x605C), word(g, 0x6064), word(g, 0x56F0),
        g + 0x4420, g + 0x6A08);
}

}  // namespace

const PamLoopConstants& NativePamLoopConstants() noexcept
{
    // Original 6374C4 / 6374D4 / 6374E4, captured as DWORDs.
    static const PamLoopConstants constants{
        floatBits(0x3F400000u), floatBits(0x3F828F5Cu), floatBits(0x3FA66666u)};
    return constants;
}

void* RunPamLoop(void* owner, void* const* workTable, void* budgetState,
                 const PamLoopBindings& b, const PamLoopConstants& constants)
{
    if (owner == nullptr)
        return b.createError(
            "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\pam_loopmain.c",
            0x8EF, nullptr, "invalid procedure parameters");

    WorkArea s;
    const std::uint32_t commonWord = load<std::uint32_t>(owner, 0x338);
    auto* ownerBytes = static_cast<unsigned char*>(owner);
    for (std::int32_t i = 0; i < word(owner, 0xC0); ++i) {
        unsigned char* const g = channel(owner, i);
        InitializePamChannel(g, workTable[i], word(owner, 0xC4), commonWord,
                             b.logErrorHandler, word(owner, 0x340));
        const auto* e = load<const unsigned char*>(owner, 0x2F0 + static_cast<std::size_t>(i) * 8);
        store(g, 0x6458, word(e, 0x3D0));
        store(g, 0x645C, std::int32_t{0x9B});
        BuildPamOrdinaryKeys(g, s.keys[i], &s.keyCounts[i]);
    }
    store(owner, 0x33C, static_cast<unsigned char>(0));
    PreparePamScaleAnchors(word(owner, 0xC0),
        reinterpret_cast<void* const*>(ownerBytes + 0x178), commonWord, b.logErrorHandler);
    for (std::int32_t i = 0; i < word(owner, 0xC0); ++i) {
        auto* g = channel(owner, i);
        store(g, 0x6450, sub32(word(g, 0x6450), 2));
    }
    std::int32_t numChannels = word(owner, 0xC0);
    for (std::int32_t i = 0; i < numChannels; ++i) {
        s.fail[i] = 1;
        s.stop[i] = 1;
    }
    std::uint32_t flags = 0x100;
    const PamSearchBudgetBounds bounds =
        ResolvePamSearchBudgetBounds(budgetState, numChannels);
    const std::int32_t passLimit = bounds.anchorPassLimit;
    std::int32_t targetBits = bounds.targetBits;
    std::int32_t maximumBits = bounds.maximumBits;
    for (std::int32_t i = 0; i < word(owner, 0xC0); ++i) {
        auto* g = channel(owner, i);
        s.items[i] = mul32(word(g, 0x6064), word(g, 0x56F0));
        if (s.items[i] == 0) {
            s.bits[i] = 0;
            flags |= 0x10000;
        } else {
            flags |= 0x2000;
            const std::int32_t available = ComputePamSlotBudgetLimit(g, b.logErrorHandler);
            s.available[i] = available;
            if (available < 1) {
                const std::int32_t nextAnchor =
                    sub32(word(g, 0x6450), available);
                store(g, 0x6450, nextAnchor);
                s.available[i] = 0;
                s.stop[i] = 0;
            }
        }
    }
    numChannels = word(owner, 0xC0);
    for (std::int32_t i = 0; i < numChannels; ++i)
        s.order[i] = i;
    // The second order slot is not consumed for a single-channel element.
    std::int32_t secondGroup = numChannels > 1 ? s.order[1] : 0;
    std::int32_t shrinkCount = 0;
    flags |= 0x80000;
    for (;;) {
        flags &= 0xFFFF77E1u;
        std::int32_t previousBits = 0;
        std::int32_t passCount = 0;
        volatile std::int32_t stabilityCount = 0;
        for (;;) {
            flags &= ~0x10u;
            const std::uint32_t passStart = flags;
            const std::int32_t passNo = passCount;
            std::int32_t totalBits = 0;
            for (std::int32_t k = 0; k < numChannels; ++k) {
                const std::int32_t index = s.order[k];
                const std::uint32_t produced = evaluateChannel(
                    owner, index, commonWord, s, b);
                totalBits = add32(totalBits, signedBits(produced));
                s.bits[index] = signedBits(produced);
            }
            if ((flags & 0x2000u) == 0)
                break;
            if ((flags & 0x100u) != 0)
                store(budgetState, 0x40C, totalBits);
            if (totalBits < scaledInteger(previousBits, constants.stabilityRatio) &&
                previousBits < scaledInteger(totalBits, constants.stabilityRatio))
                stabilityCount = add32(stabilityCount, 1);
            else
                stabilityCount = 0;
            previousBits = totalBits;
            if (totalBits > maximumBits) {
                flags = (flags & 2u) != 0 ? flags | 0x10u : passStart;
                flags = (flags & ~0xAu) | 4u;
                if (shrinkCount > 0) {
                    flags = (flags & ~0x10u) | 0x8000u;
                    shrinkCount = 0;
                }
            } else {
                flags = (flags & 4u) != 0 ? flags | 0x10u : passStart;
                flags |= 2u;
                if (totalBits >= targetBits) {
                    flags &= ~0x108u;
                    break;
                }
                flags = (flags & ~0x800u) | 8u;
                for (std::int32_t k = 0; k < numChannels; ++k) {
                    const std::int32_t index = s.order[k];
                    if (s.stop[index] == 0 && s.fail[index] == 0)
                        flags |= 0x800u;
                }
                if ((flags & 0x810u) == 0x10u) {
                    if ((flags & 0x8000u) != 0) {
                        flags &= ~0x108u;
                        break;
                    }
                    flags |= 0x8000u;
                }
            }
            flags &= ~0x100u;
            passCount = add32(passCount, 1);
            const bool shrinking = (flags & 2u) != 0;
            if (passNo >= passLimit && (shrinking || passNo >= 0x3C))
                break;
            if (shrinking) {
                if ((flags & 8u) != 0) {
                    shrinkCount = add32(shrinkCount, 1);
                    for (std::int32_t k = 0; k < numChannels; ++k) {
                        const std::int32_t index = s.order[k];
                        if (s.items[index] <= 0)
                            continue;
                        auto* g = channel(owner, index);
                        std::int32_t cut = (flags & 0x8000u) != 0 ? 1
                            : scaledInteger(totalBits, constants.stepRatio) < targetBits ? 6 : 2;
                        if (s.available[index] > cut) {
                            s.available[index] = sub32(s.available[index], cut);
                        } else {
                            cut = s.available[index];
                            s.stop[index] = 0;
                            s.available[index] = 0;
                        }
                        const std::int32_t nextAnchor = sub32(word(g, 0x6450), cut);
                        store(g, 0x6450, nextAnchor);
                        if (cut == 0)
                            s.fail[index] = static_cast<unsigned char>(
                                AdjustPamExhaustedChannel(g, 4, 0, b.logErrorHandler));
                        else
                            flags |= 0x200u;
                    }
                }
            } else {
                const std::int32_t spareBits = scaledInteger(maximumBits, constants.stepRatio);
                for (std::int32_t k = 0; k < numChannels; ++k) {
                    const std::int32_t index = s.order[k];
                    if (s.items[index] <= 0)
                        continue;
                    const std::int32_t increment = (flags & 0x8000u) != 0 ? 1
                        : totalBits > spareBits ? 5 : 2;
                    auto* g = channel(owner, index);
                    const std::int32_t nextAnchor =
                        add32(word(g, 0x6450), increment);
                    store(g, 0x6450, nextAnchor);
                    s.available[index] = add32(s.available[index], increment);
                    flags |= 0x200u;
                }
            }
            if ((flags & 0xAu) == 2u)
                break;
        }
        bool regrouped = false;
        const std::int32_t levelCount = word(owner, 0x108);
        for (std::int32_t level = 0; level < levelCount; ++level) {
            std::int32_t groupBits = 0, groupCount = 0;
            for (std::int32_t k = 0; k < word(owner, 0xC0); ++k) {
                if (word(owner, 0x12C + static_cast<std::size_t>(k) * 4) == level) {
                    groupBits = add32(groupBits, s.bits[k]);
                    s.group[groupCount++] = k;
                }
            }
            const std::int32_t groupBudget = mul32(groupCount, 0x1599);
            if (groupBits > groupBudget) {
                if (groupCount == 2)
                    secondGroup = s.group[1];
                s.order[0] = s.group[0];
                s.order[1] = secondGroup;
                numChannels = groupCount;
                maximumBits = groupBudget;
                targetBits = scaledInteger(groupBudget, constants.groupTargetRatio);
                regrouped = true;
                break;
            }
        }
        if (!regrouped) {
            flags &= ~0x80000u;
            break;
        }
    }
    for (std::int32_t i = 0; i < word(owner, 0xC0); ++i) {
        auto* g = channel(owner, i);
        NormalizePamCommitScales(g + 0x6A08,
            reinterpret_cast<std::int32_t*>(g + 0x6460),
            reinterpret_cast<std::int32_t*>(g + 0x6450));
        const std::int32_t copiedItems = mul32(word(g, 0x6060), word(g, 0x56F0));
        SnapshotPamCommitValues(g,
            static_cast<std::size_t>(static_cast<std::int64_t>(copiedItems) * 4));
    }
    for (std::int32_t i = 0; i < word(owner, 0xC0); ++i) {
        auto* e = load<unsigned char*>(owner, 0x2F0 + static_cast<std::size_t>(i) * 8);
        PublishPamGroupMetadata(channel(owner, i) + 0x6A08, e, owner);
        store(owner, 0x2D0 + static_cast<std::size_t>(i) * 4, s.bits[i]);
    }
    store(owner, 0x33C, static_cast<unsigned char>(1));
    return nullptr;
}

void* RunPamLoop(void* owner, void* const* workTable, void* budgetState,
                 const PamLoopBindings& bindings)
{
    return RunPamLoop(owner, workTable, budgetState, bindings, NativePamLoopConstants());
}

}  // namespace catb::aac::recovered
