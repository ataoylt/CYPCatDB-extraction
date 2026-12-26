# CYPCatDB 三任务服务器运行
Linux，建议复用原服务器 PyTorch CUDA 环境。python -m pip install -r requirements.txt 后 bash run.sh。可断点续跑。仅在空目录解压，切勿与旧 runs 混用。
使用包内锁定的 data 与 splits，服务器无需重建或下载 ESM。build_data.py 和 split.py 仅供追溯，重建应在另一个目录并重新审核划分及校验和。RDKit MCS 超时会受硬件影响。
采用原 PRED3 的 2894 行快照及原有参考序列映射，候选池为 GOLD/SILVER/BRONZE 且化学通过。参考序列不保证等同实验构建体。T1 是结构推导位点，枚举所选 MCS 的匹配，排除超时、匹配上限及位点集合不一致，未穷举其他等大 MCS。原子编号从 0 开始。Atom-XGB 含 ESM2。Top-k 在边界并列时按等概率随机选择的期望命中率计。
T2 标签为 CYP71/716/72/76/79/93（依次加 CYP 前缀），按分号解析。ECFP 使用底物、产物及差值。训练内四折分组选阈值，神经网络以0.5早停，候选比较与测试使用折外阈值。T3 固定 RT1/3/4/5/6 五类，缺失类别 F1 取0。counts.tsv 中 T1 为单/多位点，T2、T3 按上述顺序。
random 为主分析，按输入单位随机分层，scaffold 按底物 Murcko，链状同组，enzyme80 沿用 references.tsv 聚类。按组随机搜索使比例与类别尽量均衡。每方案固定测试集，五个种子分别抽验证组和初始化模型，验证划分可能重复。T2 骨架验证集缺 CYP72 和 CYP93，小样本仅作探索。各方案独立选型，严禁跨方案挑最高测试结果。不同方案之间可能共享样本。
按各方案五种子最终验证分数均值选最高，平局按模型名字典序。测试预测对所有候选各生成一次，汇总时从预测重算核查，不以测试分数选型。SD 为五次运行的样本标准差，不代表独立测试集不确定性。当前数据曾用于前期实验，不能宣称外部盲测。
runs/main_random.tsv 为三个主模型，selected_by_scheme.tsv 为八套方案最优，wide.tsv 为15行，seeds.tsv 为200行。pred.npz 的 y/prob 顺序对应 metrics.json 内 test_indices，T1 用 lens 拆分。结果包包含权重，只加载自己可信的模型。
