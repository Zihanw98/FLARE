# CCSN_Simple 引力版本验证（2026-11-29）

验证对象是理想气体热爆炸 `CCSN_Simple`，不是 Nuclear EOS 坍缩反弹。
512 个球壳，10 个太阳质量、1000 个太阳半径的初始恒星；切除 4 个太阳质量核心，
保留其中心引力；向第一活动单元瞬时注入 1.6e51 erg。
使用 Exact、PLM/MC、CFL=0.2，完整运行到代码时间 100，即 159285.84656366752 s
（约 1.84359 天）。没有修改流体、引力、EOS 或双能量实现。

## 旧版逐字节兼容性

基线：`5dec4db`（`conserved gravity` 提交之前）。通过 Git archive 单独构建，
没有切换当前工作区。两版的 user_problem.cpp、user_config.h 和原始参数文件逐字节
一致；运行配置仅修改输出路径、显式选择 gravity_type=0，以及 Euler 对照中的积分器。
两版使用同一 g++，默认 -O3 -flto 构建选项。

| 积分器 | 步数 | 输出文件数 | 总字节数 | 比较结果 |
|---|---:|---:|---:|---|
| 原配置 RK2 | 8755 | 880 | 82,989,272 | 全部逐字节一致 |
| Euler 对照 | 8851 | 890 | 83,924,007 | 全部逐字节一致 |

比较涵盖全部生产输出文件，包括状态快照、单位信息、初始包层和模型 metadata。
不把包含运行路径或计时信息的 stdout/build log 计入输出字节比较。
逐文件大小、SHA-256 和实际字节比较记录见 [compatibility.json](compatibility.json)。
基线完整提交号、编译器和当前框架源码哈希见 [provenance.json](provenance.json)。

## 新版能量守恒

新版 callback 目前仅接入全局 Euler，因此能量对照两组都用 Euler，其他参数相同。
两个版本都完成 8851 步至 t=100。独立诊断程序复用生产 Euler 时间推进；
其全部生产输出分别与未插入诊断的旧、新生产程序逐字节一致。

能量残差定义为：

\[
R(t)=E_{\rm gas}(t)+W(t)-[E_{\rm gas}(0)+W(0)]
 +\int_0^t(F_{E,\rm gas}+\Phi F_\rho)\cdot d\mathbf A\,dt.
\]

势能包含固定中心质量和包层自引力，自引力只计一次；按分段常密度球壳使用
三点 Gauss 积分。边界项使用实际 Euler Riemann 面通量和新旧密度对应的时间平均势，
没有用快照或单元中心速度估算通量。内边界为反射壁。
爆炸注能在初态中已完成，演化阶段不再注能。

所有相对误差均除以注能量 1.6e51 erg。

| 指标 | gravity_type=0 | gravity_type=1 |
|---|---:|---:|
| 全程最大绝对相对残差 | 4.670002324e-7 | 6.847278834e-16 |
| 最终相对残差 | +4.603089065e-7 | +2.747807388e-16 |
| 最终残差（erg） | +7.364942504e44 | +4.396491820e35 |
| 双能量同步累计增减能量（erg） | 0 | 0 |
| 全程最小 E-K（代码能量密度） | 3.296714930e-22 | 3.296714930e-22 |
| 全程最小压力（代码压力） | 2.197809954e-22 | 2.197809954e-22 |

新版在本算例中达到舍入误差量级的能量守恒，未发生负内能或负压。
约 85% 的爆炸能量已随流体流出计算域，因此只比较域内气体能量会得到错误结论。
这项结果不证明 Nuclear EOS 坍缩反弹的负热能问题已经解决。

完整汇总：[energy_summary.json](energy_summary.json)。
逐步能量账：[旧版](audit_old/output/energy_audit.csv)、[新版](audit_new/output/energy_audit.csv)。

## 重现

从 FLARE 根目录运行，使用新目录名：

```bash
python3 unit_test/compare_gravity_versions.py \
  --output tests/CCSN_Simple/gravity_comparison_new --baseline 5dec4db --jobs 3
python3 unit_test/compare_gravity_versions.py --audit-only \
  --output tests/CCSN_Simple/gravity_comparison_new
```

两个测试工具均位于 unit_test/。原有 tests/CCSN_Simple/output 保留原样。
