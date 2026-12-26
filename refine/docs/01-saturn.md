# 从火花到抛掉级间环

下文的帧号都是某一镜头内的源帧。用同名镜头和帧号可在剪辑表中查到正片帧号。T 是发射场时间，以 1969 年 7 月 16 日 13:32:00 UTC 为零。尺寸用米，直径和半径分开写。PDF 页码从文件第一页起计，纸张内页码随版本不同。

## 从发动机往上检查

|镜头和改动|依据和判断|实现|
|---|---|---|
|LB、LC 及升空段的 F‑1|原模型每台有两条近似对称的外导管。实物是一套涡轮泵排气组件接环形歧管，气体在延伸段形成冷却膜。按[喷管设计准则图 18](https://ntrs.nasa.gov/api/citations/19770009165/downloads/19770009165.pdf#page=49)、[发动机剖面和基底图](https://ntrs.nasa.gov/api/citations/19720023245/downloads/19720023245.pdf#page=141)与[包覆前照片 69-H-365](https://apollojournals.org/alsj/a11/ap11-69-H-365HR.jpg)核对。移除多出的一路，给接管和歧管补绝热包覆。喷口直径 143.5 英寸，延伸段长 64.8 英寸。下段内部的连续纵管替换为搭接衬板，取消一圈虚构的口沿螺栓。|[saturn.py](../saturn.py) 的 insulated、liner、cover、engines|
|S‑IC 底面及发动机悬挂|根据 [CR‑61390 第 4 章](https://ntrs.nasa.gov/api/citations/19720023245/downloads/19720023245.pdf#page=134)校准基底位置。隔热面距喷口约 228 英寸，约 5.79 米。四台可摆发动机各两路作动，中心机固定。喷管上游接头、蒙皮接缝和中心机泵的钟向包含推断。按 [D5‑15796‑1](https://ntrs.nasa.gov/api/citations/20160013592/downloads/20160013592.pdf#page=79)切出整流罩后部缺口，消除遮住喷管的实心封底。|[saturn.py](../saturn.py) 的 hearth、fairing 和 mounting，原 [region_stack.py](../../scenes/LB/region_stack.py)|
|一级尾翼和反推发动机|原先的八个外露小吊舱在实物照片上找不到。按[飞行手册](https://www.ibiblio.org/apollo/Documents/Saturn_V_Flight_Manual_SA_504.pdf#page=84)和 [AS‑506 构型图](https://ntrs.nasa.gov/api/citations/19700011707/downloads/19700011707.pdf#page=42)，每对反推发动机藏在整流罩内。LE.S2 第 35 帧仍封闭，第 36 帧开始显示喷流烧穿处。用开口和烧痕表示穿透，未模拟材料断裂。|[saturn.py](../saturn.py) 的 first_stage|
|四条外管、级间黑带和第三级辅助动力组件|按 [S69‑40640](https://images-assets.nasa.gov/image/S69-40640/S69-40640~orig.jpg) 局部比对，二级下部黑带上缘由 49.12 移到约 50.07 米，修正上端锥段色块，四条液氢供给管沿圆周转 45°。按[第三级平视图](https://ntrs.nasa.gov/api/citations/19700011707/downloads/19700011707.pdf#page=64)把两只 APS 放在 I 与 III 两面。隧道角度约 101°、48°，按图估读。|[saturn.py](../saturn.py) 的 second_stage 和 third_stage|
|LD 至 LE 的外摆|[AS‑506 事件表](https://klabs.org/history/history_docs/jsc_t/apollo_11_saturn_v.pdf#page=40)和[飞行电子系统手册](https://www.ibiblio.org/apollo/Documents/MSFC-IV-4-401-1-AstrionicsSystemHandbookSaturnLaunchVehicles.pdf#page=75)支持 T+20.60 秒后外侧四机张开 2°。用 1 秒完成是插值假设。转轴距喷口 5.471 米。运动同时作用于喷管、接头和尾焰。|[cant.py](../cant.py)、[check_cant.py](../check_cant.py)|

外摆取样中，外机唇口中心半径约由 4.62 变为 4.81 米。转轴数值漂移在 0.01 毫米量级以内，接头残差小于 0.2 毫米。这些是模型内的装配检查，实物安装精度未知。

## 穿过火焰看发射钟

原剪辑在 35 帧/秒和 64 帧/秒的模拟高速机之间往返，点火时钟有两处回退。新版让两卷底片各自连续播完。另剪的常速版按同一条 T 轴在七机位间取最近曝光，单帧偏差不超过 1/48 秒，不用光流补帧。正片仍保留锁紧机构的慢镜头，并在 LC.Lift 回到 T+0.30 秒，以 24 帧/秒播放 218 帧连续起飞。起飞时刻的不同定义可查 [NASA 事件表](https://www.nasa.gov/wp-content/uploads/static/history/SP-4029/Apollo_11i_Timeline.htm)。

|时间或位置|物理量|处理|
|---|---|---|
|T−8.9 到 −5.9 秒|喷口点火器、控制电磁阀和明火有各自的时序。见 [Saturn V Step by Step](https://www.nasa.gov/wp-content/uploads/static/history/afj/pdf/saturn-V-step-by-step.pdf#page=90) 与 [AS‑506 表 2‑2](https://klabs.org/history/history_docs/jsc_t/apollo_11_saturn_v.pdf#page=40)。|保留早期火花。5 号中央机收到起动命令为 −6.4 秒，1 和 3 号为 −6.1 秒，4 和 2 号各为 −6.0、−5.9 秒。涡轮排气开始显亮的延迟按画面估算。|
|约 T−3 到 −2 秒|[AS‑506 图 5‑2](https://klabs.org/history/history_docs/jsc_t/apollo_11_saturn_v.pdf#page=77)的五条推力曲线有不同斜率。|分别取样并插值。五机越过 1 MN 的估读时间约散布在 −2.96 到 −2.34 秒之间。修正过早发白的喷管、五条射流及反射光。主推力和可见光之间用饱和响应映射。避免在 24 帧画面伪造约 80 Hz 的振动。|
|T−1.6 至 +1.7 秒|达到推力要求、发射台解锁、脐带脱开、避塔机动是分立事件。|解锁 T+0.30 秒，脐带事件 T+0.63 秒，偏航开始 T+1.70 秒。避塔横向位移和角度随时间的变化是重建。|
|LC.Lift、LC.S5|湿空气冷凝、燃气、冰屑和导流槽排气具有不同速度。|在箭体附近加随箭移动的薄冷凝层，保留外部气体网格的惯性和冰屑弹道。做近壁卷吸和剪切，去除同处两次累积密度的效果。|
|LD、LE|稀薄大气中排气膨胀，基底回流随高度及关机变化。|参考 [AS‑506 图 17‑7](https://klabs.org/history/history_docs/jsc_t/apollo_11_saturn_v.pdf#page=211)调整尾焰向上包裹箭体的范围。T+135.20 秒中央机关机，四台外机到 T+161.63 秒才收到关机指令。|

推力曲线在 [buildup.py](../buildup.py)，着色和局部灯光在 [ignition.py](../ignition.py)，气体源项在 [flash.py](../flash.py)，上升段在 [vapor.py](../vapor.py)、[tower.py](../tower.py)、[ascent.py](../ascent.py)。[check_footage.py](../check_footage.py)跟踪 [KSC 70 mm 影片](https://images-assets.nasa.gov/video/KSC_69-71212-sRGB/KSC_69-71212-sRGB~medium.mp4)中黑白涂装交界，估计转录影片的时间倍率。这个拟合用到了参考上升曲线，不能再当独立加速度测量。

**流体模拟的限度**　发射井的三维气体求解用 Mantaflow，源项受各机推力和诱导速度约束。可压缩高温喷流、激波、组分燃烧和辐射传输没有联合求解。超音速内核、稀薄气体膨胀和远景冷凝层用参数化场。能检验的是喷流出现时刻、方向、包络、对周边结构照明和跨镜头连续性。画面不能提供热流密度、比冲或声压级的工程预测。

## 一级分离与二级起动

[飞行报告 §6、表 2‑2 及 20‑9](https://klabs.org/history/history_docs/jsc_t/apollo_11_saturn_v.pdf#page=41)给出的时序约束如下。T+162.10 秒二级沉底火箭开始工作，162.30 秒一级分离及反推，163.04 秒 J‑2 起动，164.04 秒起动箱排气阀事件，166.10 秒左右沉底火箭推力跌过指定阈值，166.20 秒主级工作。各事件的定义影响烟羽在第几帧出现。新版把白色反推羽流、沉底火箭、残余煤油机排气和二级浅蓝排气分开。

* 原相对运动在主级工作处直接跳到 8 m/s²。按低混合比时的推力和约 658,547 kg 质量估得约 6.67 m/s²，把 [J‑2 起动曲线](../stage_motion.py)积分两次补入级间距离。中间节点依据[早期飞行热环境报告](https://ntrs.nasa.gov/api/citations/20160013592/downloads/20160013592.pdf)估计。LE.S3 末帧间距由约 54 米变为 61 米。固体反推有效时长参考[相邻构型手册](https://ibiblio.org/apollo/Documents/MSFC-MAN-508%20Saturn%20V%20Flight%20Manual%20SA-508%201-March-1970.pdf#page=82)，保留尾气消散过程。
* [S69‑39957](https://apollojournals.org/alsj/a11/ap11-S69-39957HR.jpg) 和 [S69‑39958](https://images-assets.nasa.gov/image/S69-39958/S69-39958~large.jpg)显示扇状反推区、弧形外缘和中心残余亮带。用 [check_pressure.py](../check_pressure.py) 把投影整箭长度归一为 110.64 米。以天空至白色的 62/255 为阈值，在分离前喷口站位垂直箭轴量两端最外侧可见点，取间隔的一半。照片等效半宽约 48 米，H20 试帧 LE.S2 第 42、47 帧为 47.5、48.5 米。沿轴上移 50 米，三者是 26、32、31.5 米，仍有差异。视角、胶片响应和照片时刻未知，这组数只用于尺度检查。
* [CR‑61390 图 6.1‑1](https://ntrs.nasa.gov/api/citations/19720023245/downloads/19720023245.pdf#page=437)以一级分离面为零。四台外侧 J‑2 的轴心半径是 105 英寸，喷口在 −16 英寸，转轴在 +100 英寸，隔热屏在 +44 英寸。将过高的实心圆盘换成带切口的屏、活动帘和卡箍。该报告正文关于换装批次与[飞行趋势报告表 14](https://www.ibiblio.org/apollo/Documents/Saturn_V_Flight_Evaluation_Trend_Report_AS-501_thru_508.pdf#page=46)不一致。采纳分任务变更表，把 2.3° 改 1.3° 归到 AS‑507。AS‑506 用 2.3° 无载安装角，随推力增加渐近 1°。受载角和卡箍细节为估计。
* LE.S4 用虚拟机位从二级回看级间环。前景可见的背面压条和螺栓依照剖面比例制作。这个视角是重建。T+192.30 秒对应第 19 帧。检查 [j2.py](../j2.py)、[check_j2.py](../check_j2.py) 及 [check_interstage.py](../check_interstage.py) 可复核转轴、帘布锚点和对向运动组之间的三角网格相交情况。检查范围是指定截面、采样时刻和对象组，未涵盖舱内所有管线。

[继续查阅火箭上面级与绕月交会](02-flight.md)
