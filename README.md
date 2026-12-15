# 复原 AAC 编码器

本项目提供复原的 AAC 核心静态库。开发者可以用 CMake 单独构建和安装，也可以通过 `add_subdirectory()` 把它加入宿主工程（调用这个库的 CMake 项目）。

本核心库当前覆盖 AAC-LC 单声道和双声道。主仓库维护 QAAC 命令行前端、原生 CoreAudioToolbox、Wine 环境、音频样本和逐字节对照工具；独立构建核心库时不需要这些组件。

## 构建与安装

构建须使用 CMake 3.16 或更新版本，并使用支持 C++17 的编译器。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
cmake --install build --prefix install
```

构建目标名为 `catb_aac_recovered`，链接时使用 `catb::aac::recovered`。安装会把静态库、公开头文件和 CMake 包配置放到安装目录。使用方（链接此库的工程）可以把安装前缀加入 `CMAKE_PREFIX_PATH`，再链接导出的目标：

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

- `include/catb/aac/recovered/`：存放公开接口头文件；安装时保留原有文件名和目录路径。
- `src/analysis/`：处理 PCM 分析、变换计划、分析后端和变换阶段。
- `src/psychoacoustics/`：实现心理声学模型、PAM 量化搜索、立体声处理和模块桥接。
- `src/encoder/`：管理编码器生命周期、编码配置、LPCM 分帧、码率控制和 TNS。
- `src/bitstream/`：实现声道语法、频谱编码、帧组装、比特储备和 ADTS。
- `src/math/`：提供共享标量算术、对数和缩放函数。
- `src/detail/`：保存私有布局、捕获数据和宿主适配器。此目录不安装为公开头文件；QAAC 适配器由主仓库编译，也不属于独立核心库构建目标。
- `cmake/`：保存安装后使用的 CMake 包配置。

各模块的源文件清单由该目录下的 CMake 配置维护。新增实现必须放入所属模块；私有数据不得放在公开头文件目录。

## 数值与存储约束

量化器使用分析和心理声学阶段产生的浮点值。改变累加顺序、舍入点或融合方式会改变量化输入；改变状态写回会影响后续帧。因此，实现必须按原生次序执行这些运算和状态传递。

- 编译参数须按工具链设置：GNU/Clang 使用 `-fwrapv -fstrict-aliasing -ffp-contract=off -fno-fast-math`，MSVC 使用 `/fp:strict`。
- 原生代码分步执行乘法和加法时，编译结果必须保留两次舍入。原生明确执行融合乘加的位置使用可移植的 `std::fma`。
- 活跃计算核使用普通 C++ 运算。源码中的指令集架构（ISA）专用实现保留在注释里，构建会忽略这些代码，也不会启用 intrinsic 函数或新增硬件分派。
- 程序首次选择原生后端后会在进程生命周期内复用该结果。每条计算路径都要读取这项缓存，保持原有的后端选择时序。
- 对齐分配、对象生命周期、结构偏移、清零范围和尾部保留区共同规定数据的地址与有效范围。相关代码必须遵守这些布局和存储约定。
- 浮点与整数位模式之间使用 `memcpy` 等定义良好的对象表示复制方式转换，确保代码符合严格别名规则。
- 倒数与平方根倒数运算保留原生近似精度。精确除法或平方根可能产生不同舍入，不能替代原近似运算。

## 正确性验证

字节级正确性验证使用主仓库的原生对照流程。在主仓库启用 `CATB_AAC_ENABLE_NATIVE_TESTS` 后，请运行以下命令构建驱动并执行测试：

```sh
cmake --build build/native-aac --target qaac aac_native_matrix aac_payload_compare -j4
make -C build/native-aac test -j4 ARGS="--output-on-failure --no-tests=error"
```

测试矩阵把 AAC-LC 单声道和双声道的逐字节一致列为 expected-pass，并把 HE-AAC 和多声道项标为 expected-fail。核心编码性能测量应单独运行；并行测试调度、调试器捕获和进程启动都会增加总耗时。
