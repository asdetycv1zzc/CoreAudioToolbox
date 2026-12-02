#include "backend_six_runtime.h"

#include "analysis_tables.h"
#include "backend_zero_plan.h"
#include "backend_zero_runtime.h"
#include "transform_plan.h"
#include "detail/portable_numeric.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>
/* Retained CPUID header required only by the scalar-path runtime selector:
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
#include <cpuid.h>
#endif
*/
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
#include <cpuid.h>
#endif

namespace catb::aac::recovered {
namespace {

struct ComplexValue { float real; float imaginary; };

float fromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

float multiplyAddOrdinary(const float first, const float second,
                          const float addend) noexcept
{
    // Keep the original fused mathematical operation through the portable C++
    // library routine rather than a target-specific FMA intrinsic.
    return std::fma(first, second, addend);
}

// Captured 72B920..72BAFC: seven cosine/sine quartets of eight lanes,
// followed by the short-kernel diagonal constant at 72BAE0.
constexpr std::uint32_t kShortRotations[7][16] = {
    {0x3f800000,0x3f7ec46d,0x3f7b14be,0x3f74fa0b,0x3f6c835e,0x3f61c598,0x3f54db31,0x3f45e403,
     0x00000000,0xbdc8bd36,0xbe47c5c2,0xbe94a031,0xbec3ef15,0xbef15aea,0xbf0e39da,0xbf226799},
    {0x3f800000,0x3f7b14be,0x3f6c835e,0x3f54db31,0x3f3504f3,0x3f0e39da,0x3ec3ef15,0x3e47c5c2,
     0x00000000,0xbe47c5c2,0xbec3ef15,0xbf0e39da,0xbf3504f3,0xbf54db31,0xbf6c835e,0xbf7b14be},
    {0x3f800000,0x3f74fa0b,0x3f54db31,0x3f226799,0x3ec3ef15,0x3dc8bd36,0xbe47c5c2,0xbef15aea,
     0x00000000,0xbe94a031,0xbf0e39da,0xbf45e403,0xbf6c835e,0xbf7ec46d,0xbf7b14be,0xbf61c598},
    {0x3f800000,0x3f6c835e,0x3f3504f3,0x3ec3ef15,0x00000000,0xbec3ef15,0xbf3504f3,0xbf6c835e,
     0x00000000,0xbec3ef15,0xbf3504f3,0xbf6c835e,0xbf800000,0xbf6c835e,0xbf3504f3,0xbec3ef15},
    {0x3f800000,0x3f61c598,0x3f0e39da,0x3dc8bd36,0xbec3ef15,0xbf45e403,0xbf7b14be,0xbf74fa0b,
     0x00000000,0xbef15aea,0xbf54db31,0xbf7ec46d,0xbf6c835e,0xbf226799,0xbe47c5c2,0x3e94a031},
    {0x3f800000,0x3f54db31,0x3ec3ef15,0xbe47c5c2,0xbf3504f3,0xbf7b14be,0xbf6c835e,0xbf0e39da,
     0x00000000,0xbf0e39da,0xbf6c835e,0xbf7b14be,0xbf3504f3,0xbe47c5c2,0x3ec3ef15,0x3f54db31},
    {0x3f800000,0x3f45e403,0x3e47c5c2,0xbef15aea,0xbf6c835e,0xbf74fa0b,0xbf0e39da,0x3dc8bd36,
     0x00000000,0xbf226799,0xbf7b14be,0xbf61c598,0xbec3ef15,0x3e94a031,0x3f54db31,0x3f7ec46d}
};

// 224970.c, normalized eight-point portion before and after the transpose.
// The two diagonal products fuse separately with an already rounded product.
void shortEight(const ComplexValue* x, ComplexValue* y) noexcept
{
    const float h = fromBits(0x3f3504f3);
    const float r04 = x[0].real + x[4].real;
    const float r62 = x[6].real + x[2].real;
    const float r15 = x[1].real + x[5].real;
    const float r73 = x[7].real + x[3].real;
    const float rd04 = x[0].real - x[4].real;
    const float rd62 = x[6].real - x[2].real;
    const float rd15 = x[1].real - x[5].real;
    const float rd73 = x[7].real - x[3].real;
    const float b04 = x[0].imaginary + x[4].imaginary;
    const float b62 = x[6].imaginary + x[2].imaginary;
    const float b15 = x[1].imaginary + x[5].imaginary;
    const float b73 = x[7].imaginary + x[3].imaginary;
    const float bd04 = x[0].imaginary - x[4].imaginary;
    const float bd62 = x[6].imaginary - x[2].imaginary;
    const float bd15 = x[1].imaginary - x[5].imaginary;
    const float bd73 = x[7].imaginary - x[3].imaginary;
    const float rEven = r04 + r62;
    const float rEvenDifference = r04 - r62;
    const float rOdd = r73 + r15;
    const float rOddDifference = r73 - r15;
    const float bEven = b04 + b62;
    const float bEvenDifference = b04 - b62;
    const float bOdd = b73 + b15;
    const float bOddDifference = b73 - b15;
    const float roundedR = rd15 * h;
    const float roundedB = bd15 * h;
    const float diagonalRPlus = multiplyAddOrdinary(rd73, h, roundedR);
    const float diagonalRMinus = multiplyAddOrdinary(rd73, h, -roundedR);
    const float diagonalBPlus = multiplyAddOrdinary(bd73, h, roundedB);
    const float diagonalBMinus = multiplyAddOrdinary(bd73, h, -roundedB);
    const float rPlus = rd04 + diagonalRPlus;
    const float rMinus = rd04 - diagonalRPlus;
    const float bPlus = bd04 + diagonalBPlus;
    const float bMinus = bd04 - diagonalBPlus;
    const float rCrossPlus = rd62 + diagonalRMinus;
    const float rCrossMinus = diagonalRMinus - rd62;
    const float bCrossPlus = bd62 + diagonalBMinus;
    const float bCrossMinus = diagonalBMinus - bd62;
    y[0] = {rEven + rOdd, bEven + bOdd};
    y[4] = {rEven - rOdd, bEven - bOdd};
    y[2] = {rEvenDifference - bOddDifference, bEvenDifference + rOddDifference};
    y[6] = {rEvenDifference + bOddDifference, bEvenDifference - rOddDifference};
    y[1] = {rPlus - bCrossPlus, bPlus + rCrossPlus};
    y[7] = {rPlus + bCrossPlus, bPlus - rCrossPlus};
    y[3] = {rMinus - bCrossMinus, bMinus + rCrossMinus};
    y[5] = {rMinus + bCrossMinus, bMinus - rCrossMinus};
}

void runShort64(const float* real, const float* imaginary,
                float* outputReal, float* outputImaginary) noexcept
{
    ComplexValue transposed[8][8];
    for (std::size_t lane = 0; lane < 8; ++lane) {
        ComplexValue input[8], output[8];
        for (std::size_t row = 0; row < 8; ++row)
            input[row] = {real[row * 8 + lane], imaginary[row * 8 + lane]};
        shortEight(input, output);
        for (std::size_t row = 0; row < 8; ++row)
            transposed[row][lane] = output[row];
    }
    // Native 224970 rotates with FMSUB(cos, real, rounded(sin*imag)).
    for (std::size_t row = 1; row < 8; ++row) {
        for (std::size_t lane = 0; lane < 8; ++lane) {
            const ComplexValue input = transposed[row][lane];
            const float c = fromBits(kShortRotations[row - 1][lane]);
            const float s = fromBits(kShortRotations[row - 1][8 + lane]);
            const float roundedImaginary = s * input.imaginary;
            const float roundedReal = s * input.real;
            transposed[row][lane] = {
                multiplyAddOrdinary(c, input.real, -roundedImaginary),
                multiplyAddOrdinary(c, input.imaginary, roundedReal)};
        }
    }
    for (std::size_t row = 0; row < 8; ++row) {
        ComplexValue output[8];
        shortEight(transposed[row], output);
        for (std::size_t lane = 0; lane < 8; ++lane) {
            outputReal[lane * 8 + row] = output[lane].real;
            outputImaginary[lane * 8 + row] = output[lane].imaginary;
        }
    }
}

// 16CE80.c uses completed sums followed by MUL for its diagonal branches;
// 7FA460/7FA480 contain 3F3504F4/BF3504F4, distinct from 224970.
void longEight(const ComplexValue* x, ComplexValue* y) noexcept
{
    const float hp = fromBits(0x3f3504f4);
    const float hn = fromBits(0xbf3504f4);
    const float r04 = x[4].real + x[0].real;
    const float b04 = x[4].imaginary + x[0].imaginary;
    const float rd04 = x[0].real - x[4].real;
    const float bd04 = x[0].imaginary - x[4].imaginary;
    const float r26 = x[6].real + x[2].real;
    const float b26 = x[6].imaginary + x[2].imaginary;
    const float rd26 = x[2].real - x[6].real;
    const float bd26 = x[2].imaginary - x[6].imaginary;
    const float r15 = x[5].real + x[1].real;
    const float b15 = x[5].imaginary + x[1].imaginary;
    const float rd15 = x[1].real - x[5].real;
    const float bd15 = x[1].imaginary - x[5].imaginary;
    const float r37 = x[7].real + x[3].real;
    const float b37 = x[7].imaginary + x[3].imaginary;
    const float rd37 = x[3].real - x[7].real;
    const float bd37 = x[3].imaginary - x[7].imaginary;
    const float re = r26 + r04;
    const float be = b26 + b04;
    const float ro = r37 + r15;
    const float bo = b37 + b15;
    const float red = r04 - r26;
    const float bed = b04 - b26;
    const float rod = r15 - r37;
    const float bod = b15 - b37;
    const float rp = rd04 + bd26;
    const float rm = rd04 - bd26;
    const float bp = bd04 + rd26;
    const float bm = bd04 - rd26;
    const float diagonalA = (rd15 + bd37) * hp;
    const float diagonalB = (rd15 - bd37) * hn;
    const float diagonalC = (bd15 - rd37) * hp;
    const float diagonalD = (bd15 + rd37) * hn;
    const float diagonalAC = diagonalA + diagonalC;
    const float diagonalCA = diagonalC - diagonalA;
    const float diagonalDB = diagonalD + diagonalB;
    const float diagonalBD = diagonalB - diagonalD;
    y[0] = {re + ro, be + bo};
    y[4] = {re - ro, be - bo};
    y[2] = {red + bod, bed - rod};
    y[6] = {red - bod, bed + rod};
    y[1] = {rp + diagonalAC, bm + diagonalCA};
    y[5] = {rp - diagonalAC, bm - diagonalCA};
    y[3] = {rm + diagonalBD, bp + diagonalDB};
    y[7] = {rm - diagonalBD, bp - diagonalDB};
}

void four(const ComplexValue* x, ComplexValue* y) noexcept
{
    const float r02 = x[0].real + x[2].real;
    const float b02 = x[0].imaginary + x[2].imaginary;
    const float rd02 = x[0].real - x[2].real;
    const float bd02 = x[0].imaginary - x[2].imaginary;
    const float r13 = x[1].real + x[3].real;
    const float b13 = x[1].imaginary + x[3].imaginary;
    const float rd13 = x[1].real - x[3].real;
    const float bd13 = x[1].imaginary - x[3].imaginary;
    y[0] = {r02 + r13, b02 + b13};
    y[2] = {r02 - r13, b02 - b13};
    y[1] = {rd02 + bd13, bd02 - rd13};
    y[3] = {rd02 - bd13, bd02 + rd13};
}

// 1D5AC0: all quarter-length reversed indices, plus the zero sentinel.
std::uint32_t reverseBits(std::uint32_t index, std::uint32_t bits) noexcept
{
    std::uint32_t reversed = 0;
    for (std::uint32_t bit = 0; bit < bits; ++bit) {
        reversed = (reversed << 1) | (index & 1);
        index >>= 1;
    }
    return reversed;
}

// 1D5B30's quadrant folds of captured sine seed 7FA6A0. At zero the native
// subtraction is +0 - +0, retaining +0 instead of a sign-bit toggle.
float seedSine(std::uint32_t index) noexcept
{
    const float* const seed = NativeBackendZeroStageSeed();
    index &= 1023;
    if (index <= 256)
        return seed[index];
    if (index <= 512)
        return seed[512 - index];
    if (index <= 768)
        return 0.0f - seed[index - 512];
    return 0.0f - seed[1024 - index];
}

// Normalizes 1D5B30's reached stage lengths 16,128,512 into the same packed
// coefficient layout: four-lane batches for stage16, eight for later stages.
float* buildStage(float* destination, std::uint32_t length,
                  std::uint32_t radix, std::uint32_t lanes) noexcept
{
    const std::uint32_t subLength = length / radix;
    const std::uint32_t seedStep = 1024 / length;
    for (std::uint32_t base = 0; base < subLength; base += lanes) {
        for (std::uint32_t branch = 1; branch < radix; ++branch) {
            for (std::uint32_t lane = 0; lane < lanes; ++lane) {
                const std::uint32_t phase = branch * (base + lane) * seedStep;
                destination[lane] = seedSine(phase + 256);
                destination[lanes + lane] = 0.0f - seedSine(phase);
            }
            destination += 2 * lanes;
        }
    }
    return destination;
}

std::int32_t createPlan(void** output, std::uint32_t exponent,
                         std::int32_t option, std::int32_t hint)
{
    if (NativeAnalysisBackendSelector() == 0)
        return CreateOwnedMidsizeBackendZeroPlan(output, exponent, option, hint);
    if (output == nullptr)
        return -8;
    if (NativeAnalysisBackendSelector() != 6 || (exponent != 6 && exponent != 9))
        return -15;
    if (option != 8)
        return -16;
    const std::size_t length = std::size_t{1} << exponent;
    const std::size_t allocationBytes = exponent == 6 ? 0xd0 :
        ((length * 8 + 0x47) & ~std::size_t{63}) +
        ((length + 0x43) & ~std::size_t{63}) + 0x100;
    void* const allocation = ::operator new(
        allocationBytes, std::align_val_t{64}, std::nothrow);
    if (allocation == nullptr)
        return -9;
    std::memset(allocation, 0, 0x90);
    auto* const plan = ::new (allocation) ComplexTransformPlan;
    plan->exponent = static_cast<std::int32_t>(exponent);
    plan->reserved_14 = static_cast<std::uint32_t>(hint);
    plan->reserved_1c[0] = 1;
    std::memcpy(static_cast<unsigned char*>(allocation) + 0x28,
                &allocation, sizeof(allocation));
    if (exponent == 9) {
        auto* const permutation = ::new (static_cast<void*>(
            static_cast<unsigned char*>(allocation) + 0x90)) std::uint32_t[129];
        for (std::uint32_t index = 0; index < 128; ++index)
            permutation[index] = reverseBits(index, 7) * 2;
        permutation[128] = 0;
        plan->permutationTable = permutation;
        const auto address = reinterpret_cast<std::uintptr_t>(permutation + 129);
        void* const coefficientStorage = reinterpret_cast<void*>(
            (address + 63) & ~std::uintptr_t{63});
        const auto coefficientOffset = static_cast<unsigned char*>(coefficientStorage) -
            static_cast<unsigned char*>(allocation);
        auto* const coefficients = ::new (coefficientStorage)
            float[(allocationBytes - static_cast<std::size_t>(coefficientOffset)) / sizeof(float)];
        plan->stageCoefficients = coefficients;
        float* next = buildStage(coefficients, 16, 4, 4);
        next = buildStage(next, 128, 8, 8);
        (void)buildStage(next, 512, 4, 8);
        plan->workspaceBytes = 4096;
    }
    plan->kind = 5;
    *output = plan;
    return 0;
}

// 16CE80 long rotations: round cosine products, then fuse sine products.
ComplexValue rotateLong(ComplexValue input, float c, float s) noexcept
{
    const float real = c * input.real;
    const float imaginary = c * input.imaginary;
    return {multiplyAddOrdinary(-s, input.imaginary, real),
            multiplyAddOrdinary(s, input.real, imaginary)};
}

void runStage(ComplexValue* values, const float* coefficients,
              std::uint32_t length, std::uint32_t radix,
              std::uint32_t lanes) noexcept
{
    const std::uint32_t subLength = length / radix;
    const std::uint32_t bits = radix == 4 ? 2 : 3;
    for (std::uint32_t group = 0; group < 512; group += length) {
        for (std::uint32_t lane = 0; lane < subLength; ++lane) {
            ComplexValue input[8], output[8];
            input[0] = values[group + lane];
            for (std::uint32_t branch = 1; branch < radix; ++branch) {
                const std::uint32_t index = group + reverseBits(branch, bits) * subLength + lane;
                const std::uint32_t coefficient = (lane / lanes) * (radix - 1) * lanes * 2 +
                    (branch - 1) * lanes * 2 + lane % lanes;
                input[branch] = rotateLong(values[index], coefficients[coefficient],
                                          coefficients[coefficient + lanes]);
            }
            if (radix == 4)
                four(input, output);
            else
                longEight(input, output);
            for (std::uint32_t branch = 0; branch < radix; ++branch)
                values[group + branch * subLength + lane] = output[branch];
        }
    }
}

void runLong512(const float* real, const float* imaginary,
                float* outputReal, float* outputImaginary,
                const ComplexTransformPlan* plan) noexcept
{
    // 16CE80's first pass transposes eight input lanes into four-lane complex
    // scratch blocks. Separate fields below preserve those scalar C operations.
    ComplexValue values[512];
    const auto* const permutation = static_cast<const std::uint32_t*>(plan->permutationTable);
    for (std::uint32_t base = 0; base < 128; base += 8) {
        for (std::uint32_t lane = 0; lane < 8; ++lane) {
            const std::uint32_t sample = base + lane;
            ComplexValue input[4], output[4];
            for (std::uint32_t branch = 0; branch < 4; ++branch)
                input[branch] = {real[sample + branch * 128], imaginary[sample + branch * 128]};
            four(input, output);
            const std::uint32_t destination = permutation[sample] * 2;
            for (std::uint32_t branch = 0; branch < 4; ++branch)
                values[destination + branch] = output[branch];
        }
    }
    const auto* const coefficients = static_cast<const float*>(plan->stageCoefficients);
    runStage(values, coefficients, 16, 4, 4);
    runStage(values, coefficients + 24, 128, 8, 8);
    runStage(values, coefficients + 248, 512, 4, 8);
    for (std::uint32_t index = 0; index < 512; ++index) {
        outputReal[index] = values[index].real;
        outputImaginary[index] = values[index].imaginary;
    }
}

void runForward(float* real, float* imaginary, float* outputReal,
                float* outputImaginary, void* planStorage, void*)
{
    const auto* const plan = static_cast<const ComplexTransformPlan*>(planStorage);
    if (plan == nullptr || plan->kind != 5 || plan->scaleEnabled != 0)
        return;
    if (plan->exponent == 6)
        runShort64(real, imaginary, outputReal, outputImaginary);
    else if (plan->exponent == 9)
        runLong512(real, imaginary, outputReal, outputImaginary, plan);
}

void* allocateWorkspace(std::int32_t bytes)
{
    return ::operator new(static_cast<std::size_t>(bytes),
                          std::align_val_t{64}, std::nothrow);
}
void releaseWorkspace(void* storage)
{
    if (storage != nullptr)
        ::operator delete(storage, std::align_val_t{64});
}

}  // namespace

std::int32_t NativeAnalysisBackendSelector() noexcept
{
    // Preserve the native process-lifetime cache and feature-selection order.
    // All selected numerical implementations now use scalar C++ code.
    static const std::int32_t selector = [] {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
        unsigned int a = 0, b = 0, c = 0, d = 0;
        if (!__get_cpuid(0, &a, &b, &c, &d))
            return 0;
        const bool intel = b == 0x756e6547 && d == 0x49656e69 && c == 0x6c65746e;
        if (__builtin_cpu_supports("avx")) {
            if (intel && __builtin_cpu_supports("fma") && __builtin_cpu_supports("avx2") &&
                __builtin_cpu_supports("bmi") && __builtin_cpu_supports("bmi2"))
                return 6;
            return 5;
        }
        if (!__get_cpuid(1, &a, &b, &c, &d))
            return 0;
        if ((c & (1u << 19)) != 0)
            return 4;
        if ((c & ((1u << 22) | (1u << 9))) == ((1u << 22) | (1u << 9)))
            return 3;
        if ((c & (1u << 9)) != 0)
            return 2;
        if ((c & 1u) != 0)
            return 1;
#endif
        return 0;
    }();
    return selector;
}

const AnalysisInitializationBindings& NativeMidsizeAnalysisInitializationBindings() noexcept
{
    static const AnalysisInitializationBindings bindings = [] {
        auto value = UnscaledMidsizeAnalysisInitializationBindings();
        value.initializePlan = createPlan;
        value.allocateWorkspace = allocateWorkspace;
        value.releaseWorkspace = releaseWorkspace;
        return value;
    }();
    return bindings;
}

void BindNativeMidsizeAnalysisForward(AnalysisNumericalBindings& bindings) noexcept
{
    if (NativeAnalysisBackendSelector() == 6)
        bindings.complex.forwardDispatch = runForward;
}

}  // namespace catb::aac::recovered
