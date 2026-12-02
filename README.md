# 复原 AAC 编码器

本项目提供复原的 AAC 核心静态库，可独立使用 CMake 构建、安装，也可通过 `add_subdirectory()` 嵌入宿主工程。它从主仓库的工程化实现复制而来，原目录保留，编码算法、公开头文件和私有数据未因拆分而修改。

当前维护范围是 AAC-LC 单声道和双声道。QAAC 命令行前端、原生 CoreAudioToolbox、Wine 环境、音频样本和逐字节对照工具由主仓库管理，不是构建本核心库的前置条件。

## 构建与安装

需要 CMake 3.16 或更新版本，以及支持 C++17 的编译器。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
cmake --install build --prefix install
```

构建目标为 `catb_aac_recovered`，链接接口为 `catb::aac::recovered`。安装目录包含静态库、公开头文件和 CMake 包配置。消费方可设置 `CMAKE_PREFIX_PATH` 指向安装前缀，然后链接导出的目标：

```cmake
find_package(catb_aac_recovered CONFIG REQUIRED)
target_link_libraries(your_target PRIVATE catb::aac::recovered)
```

也可以直接将本项目加入宿主构建：

```cmake
add_subdirectory(recovered-aac)
target_link_libraries(your_target PRIVATE catb::aac::recovered)
```

## 目录职责

- `include/catb/aac/recovered/`：公开接口，保留现有头文件名与安装路径。
- `src/analysis/`：PCM 分析、变换计划、分析后端和变换阶段。
- `src/psychoacoustics/`：心理声学模型、PAM 量化搜索、立体声处理及模块桥接。
- `src/encoder/`：编码器生命周期、配置、LPCM 分帧、码率控制及 TNS。
- `src/bitstream/`：声道语法、频谱编码、帧组装、比特储备和 ADTS。
- `src/math/`：共享标量算术、对数与缩放。
- `src/detail/`：私有布局、捕获数据和宿主适配器，不安装为公开头文件。QAAC 适配器由主仓库编译，不属于独立核心库目标。
- `cmake/`：安装后的 CMake 包配置。

每个模块的源文件清单由其目录下的 CMake 配置维护。新增实现应放入所属模块，不将私有数据暴露到公开头文件目录。

## 数值与存储约束

编码结果依赖原生实现的求和顺序、舍入点、融合运算和状态传递，不能通过改变这些行为换取速度。

- GNU/Clang 保持 `-fwrapv -fstrict-aliasing -ffp-contract=off -fno-fast-math`，MSVC 保持 `/fp:strict`。
- 独立乘法与加法不能任意融合；原生明确融合的运算继续使用可移植 `std::fma`。
- 活跃计算核使用普通 C++。原有 ISA 专用实现保留在注释中，不启用 intrinsics 或新的硬件分派。
- 原生后端选择仍按进程生命周期缓存，不能为了统一计算路径而绕过它。
- 对齐分配、类型生命周期、结构偏移、清零范围和保留尾部必须保持原有约定。
- 浮点与整数位模式通过 `memcpy` 等定义良好的表示复制转换，不恢复有严格别名风险的指针访问。
- 近似倒数与平方根倒数模型保留原生精度，不替换成精确除法或平方根。

## 正确性验证

本项目复用主仓库现有的原生逐字节对照流程，不在拆分时增加测试或修改通过预期。在主仓库启用 `CATB_AAC_ENABLE_NATIVE_TESTS` 后，构建现有驱动并运行：

```sh
cmake --build build/native-aac --target qaac aac_native_matrix aac_payload_compare -j4
make -C build/native-aac test -j4 ARGS="--output-on-failure --no-tests=error"
```

AAC-LC 单声道和双声道应逐字节通过；HE-AAC 和多声道沿用现有 expected-fail 预期。性能测量与并行回归分开执行，避免将测试调度、调试器捕获和进程启动时间混作核心编码耗时。
