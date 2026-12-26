# 从抛塔到两船分开

这里的时间都用任务时 GET，起点为 1969 年 7 月 16 日 13:32:00 UTC。例外是发射初段采用同一零点的秒数。源帧按 1 起算，有前置余量的镜头按实际片段编号。文中报告和图纸的页码按 PDF 文件计算。

## 把缺失的上面级接回去

原来从级间环坠落剪到地球上方，观众很难判断逃逸塔与第二级何时离开。新增了相接的四个视角。原项目中不同时期的飞行器分散在多个 .blend 文件。用 [link_stages.py](../link_stages.py) 组合硬件，再由 [boost.py](../boost.py) 和 [boost_nav.py](../boost_nav.py) 分别处理几何和运动。机位、固体燃料燃烧亮度、短时间角运动是重建。

|镜头|核对结果|建模方法|
|---|---|---|
|D.Cover 第 49 帧，D.Port|T+197.9 秒抛塔，随后从指令舱一侧看已离开的塔。塔架带走助推防护罩，指令舱的本体保留。|按[抛塔系统技术总结 TN D‑7083](https://ntrs.nasa.gov/api/citations/19730010175/downloads/19730010175.pdf#page=7)重建双喷口和偏心力矩。总冲量约 36,700 lbf·s，约 1.25 秒。重做罩裙、局部净空及连接点。|
|D.Stage 第 43 帧，D.Aft 第 120 帧|T+549.0 秒二、三级分离。T+552.20 秒第三级 J‑2 起动。|按[手册](https://www.ibiblio.org/apollo/Documents/Saturn_V_Flight_Manual_SA_504.pdf#page=17)和[二级资料](https://www.apolloexplorer.co.uk/pdf/saturnv/Second%20Stage.pdf#page=6)区分四枚二级反推、两枚三级沉底火箭及主机时钟。按[三级资料](https://www.apolloexplorer.co.uk/pdf/saturnv/Third%20Stage.pdf#page=4)和[储箱技术报告](https://ntrs.nasa.gov/api/citations/19720013818/downloads/19720013818.pdf#page=8)补框环、腹板和箱底。|
|D.Parking、D.Ignition、D.Dawn、D.S1|约 191 km 停泊轨道，绕过夜半球再点火。第二次点火在 002:44:16.20，地球边缘日出约 002:48:27，关机约 002:50:03。|按两次不同的起动过程设置近透明的氢氧尾流。[飞行报告第 7 章](https://www.ibiblio.org/apollo/Documents/lvfea-AS506-Apollo11.pdf)给出的前 2.5 秒冲量分别为 857,243 和 794,114 N·s，逐段积分核对。|

[check_boost.py](../check_boost.py) 在 D.Cover 第 49–66 帧及 D.Stage 第 43–70 帧，对罩与飞船、二级与三级的指定截面做实际渲染网格相交测试。装配初稿两组都有穿插，修订后均为零。罩的局部避让量根据现有模型调整，不能用作原件尺寸。

[azimuth.py](../azimuth.py) 依据[项目坐标系规定](https://static1.squarespace.com/static/567433669cadb6ac8da3ff92/t/59e27b03b1ffb6cc78d30ae4/1508014907290/1965-06-01%2BProject%2BApollo%2BCoordinate%2BSystem%2BStandards%2BApproved%2BData.pdf#page=14)及 [69‑HC‑718](https://apollojournals.org/alsj/a11/ap11-69-HC-718.jpg) 校准舱门对发射塔的方位。按[指令服务舱手册](https://www.ibiblio.org/apollo/ApolloProjectOnline/Documents/SMA2A-03-BLOCK%20II%20Volume%201%2019691015/aoh-v1-2-12-crew.pdf#page=56)把外部泛光灯的挂点移到服务舱。

## 让日出与机上记录同场

[导航程序](../navigation.py)从[发射任务轨道表 NASA CR‑61291](https://ntrs.nasa.gov/api/citations/19690026499/downloads/19690026499.pdf#page=71)读取有限节点，在发射系、地球自转系和太阳方向间转换。轨道表属于任务设计资料，关键事件用飞后时间校正。[check_navigation.py](../check_navigation.py) 复算 18 处节点，半径与表中舍入值的最大差约 0.12 米。这是抄表与转换的一致性检查。没有把它当成实际轨道误差。

不计折射时日面上缘、中心及下缘出地球边缘分别约为 GET 10,106.7、10,109.3、10,111.8 秒。机上有人在 002:48:27 提到太阳。机上转写本 [AS11‑CM](https://www.nasa.gov/wp-content/uploads/2026/01/as11-cm.pdf#page=43) 与[飞行日志](https://apollojournals.org/afj/ap11fj/02earth-orbit-tli.html#0024827)的说话人归属不一，画面只借这句定位日出。暮光颜色和地平线晕光的视觉权重见 [tli.py](../tli.py)。

## 调头、对接、抽出登月舱

采用[任务报告第 7 章表 III、§4.4、§8.6.1](https://www.nasa.gov/wp-content/uploads/static/apollo50th/pdf/A11_MissionReport.pdf#page=118)与[原始通话及飞行日志](https://apollojournals.org/afj/ap11fj/03tde.html)作时间约束。下列姿态保持点是为连接前后视角估算的。漫长的远距离机动明确压时，最后接近平滑切回常速。

* 003:17:04.6 左右，指令服务舱脱离。原 D.S2 的初始位移有约 1.22 米跳变。改用约 7.1 秒、总增速 0.7 ft/s 的推离段，第 105 帧已分开约 0.23 米。高增益天线在 D.Arm 展开，8 秒行程参考[相邻任务报告](https://www.nasa.gov/wp-content/uploads/static/history/alsj/a410/A08_MissionReport.pdf#page=92)，属类推。
* D.Turn 用 16 倍速展现完整掉头和短暂停顿，主动转动时均速约 1.75°/s。D.S3 以 48 倍速展示返回，D.S4 修补约 0.33 米的空间跳变。D.S5 第 36 帧约为 003:24:03.7，探头被捕获，随后收回和锁紧。末段接近速度取 0.030 m/s。见 [rendezvous.py](../rendezvous.py)。
* D.Extract 第 67 帧对应约 004:16:59，按任务报告把登月舱从转接器中拉出。该段 4 倍速，切回 D.S6 的前置帧时仍沿同一轨迹运动。任务表中短暂发动机动作、锁扣释放、飞行员口头通报的时刻应分别理解。

### 装得进去，也要出得来

按[整流转接器教材](https://www.ibiblio.org/apollo/Documents/Apollo%20Training%20Structural%20and%20Mechanical%20Subsystems%200401196.pdf#page=70)、[阿波罗构型资料](https://ntrs.nasa.gov/api/citations/19730060772/downloads/19730060772.pdf#page=24)和[登月舱剖面图](https://apollojournals.org/alsj/LM04_Lunar_Module_ppLV1-17.pdf#page=13)，将错用的等径段重建为约 8°58′ 的锥壁。下端半径 3.302 米，铰接站位半径约 2.976 米。采用带独立轴颈的四扇板。[adapter.py](../adapter.py)、[check_adapter.py](../check_adapter.py) 对关闭、翻开、通过开口的各装配体检查顶点和三角形。

原版 [kit/shared.py](../../kit/shared.py) 按两套坐标构造落地和收拢姿态。上支点半径 3.061 m 已经大于新锥壁同一高度的外径之半。展开时主支柱长约 3.015 m，收拢时约 2.819 m，足垫仍然水平。观察 1969 年 4 月 4 日 [S69‑32396](https://images-assets.nasa.gov/image/S69-32396/S69-32396~orig.jpg)、[KSC‑69P‑0245](https://apollojournals.org/alsj/a11/ap11-KSC-69P-0245.jpg) 和 [NASA 起落架总结图 2](https://ntrs.nasa.gov/api/citations/19720018253/downloads/19720018253.pdf#page=12)，收拢时足垫随主柱转过较大的角度，膝部折入下降级底面以内。照片中的第四根探针在升空前已从梯子一侧拆除，见[照片说明](https://www.nasa.gov/wp-content/uploads/static/history/alsj/a11/images11.html#S6932396)。照片只用于判断构型，飞行中的隔热层和载荷另看 [AS11‑44‑6574](https://apollojournals.org/alsj/a11/AS11-44-6574HR.jpg)。

[双视角拟合](../fit_lm5.py)用四个足垫的椭圆、喷管口、上铰点和连接套估计姿态。未施加转接器净空限制时，径向支点的拟合值约 2.89 m。把支点半径从 2.78 变到 2.89 m，拟合的收拢角始终约 44.2° 至 44.3°，连接套的位置约为从足垫到上铰点的 37.5%。[支柱模型](../lmrig.py)为转接器内衬、支承和控制线留出空间，取 2.78 m、44.3° 和 37.5%。首张照片按 1260 像素宽的裁切重投影，足垫及喷管中心坐标的均方根残差约 6 像素。这里没有工厂级的标定和公差尺寸。上铰点、安装高度和卡座位置都是受约束的重建值。

主支柱绕上铰点转动，长度保持约 3.136 m。用两杆的交点确定左右膝部。收拢后主柱内倾约 16.5°，足垫球铰的半径约 1.889 m。三根探针枢轴跟随足垫，探针杆末端落在卡座内。支承弹簧、导向舌和切线器用同一个接收座的坐标系。断线前缆芯端面保留约 0.02 mm 的建模间隙，弹开过程校验了线缆回弹和卡箍与紧固件的净空。

在最终 D.S2 的闭合姿态，约 58 万个顶点中离内衬最近约 16 mm，底面余量约 122 mm。开瓣从第 12 至 204 帧共检查 193 帧，舱体、天线、面板之间所测的三角形未相交。抽出从切断处开始取 379 个样本，至轴向行程约 3.25 m，除四组承托垫与支座的设计接触外未发现相交。静态支架按机构分组，连接销不是自由飞行物。帧间、未建模软管和支架自身受力变形都不在这项离散检查之内。

### 对接机构的两个方向

原 [F/base.py](../../scenes/F/base.py) 调用关闭探头显示的飞船，登月舱 [region_seal.py](../../scenes/F/region_seal.py) 封住舱口。这对已连接的近景没有明显影响，脱离时会显得两舱直接滑开。用 [link_probe.py](../link_probe.py) 把 D.S5 的完整探头、锥座、套筒和捕获件带入四个 F 场景。根据[飞行手册 §2.13](https://www.ibiblio.org/apollo/ApolloProjectOnline/Documents/SMA2A-03-BLOCK%20II%20Volume%201%2019691015/aoh-v1-2-13-dock.pdf#page=16)和[研制总结 TN D‑6854](https://ntrs.nasa.gov/api/citations/19720018207/downloads/19720018207.pdf#page=33)将最大行程由旧几何推得的 0.290 改成 0.254 米。捕获爪与环形锁扣分开动作。发射时探头收回，[飞行记录](https://apollojournals.org/afj/ap11fj/02earth-orbit-tli.html#0014006)有在地球轨道检查伸出的过程。

[probe.py](../probe.py) 让 D.S5 第 36–180 帧和 F.S1 第 19–119 帧服从同一约束。两个贴合面之间的数值漂移约百分之一毫米。F.S1 的探头前端到第 101 帧才退出锥座。

## 绕月后留下一个人

E.Brake 的开机点取 GET 075:49:50.37。用约 2.09 m/s² 的加速度驱动悬挂带响应。随后通过两舱之间的几次观察、调整姿态和分离，先给出相对方位，再进入单船视角。Collins 的空间位置通过 Columbia 观察窗和原始无线电交代。

[任务报告 §4.9](https://www.nasa.gov/wp-content/uploads/static/apollo50th/pdf/A11_MissionReport.pdf#page=36) 的 0.4 ft/s 来自登月舱制导系统，描述登月舱自身的速度增量。两个分离质量约为 15,279 kg 和 16,818 kg。短时忽略外力差，按动量守恒，指令服务舱反向约 0.111 m/s。因此两舱相对张开速度约 **0.233 m/s**。弹簧自由行程约 1.715 秒是模型推算。脉冲宽度和阀门次序根据所需冲量构造。

|镜头|任务时或事件|重建细节|
|---|---|---|
|F.S1、F.Clear、F.S2|100:12:00 起|先弹开，随后分别调整。约第 46 秒间隔 10.6 米，约第 99 秒由另一船修整，两船近距观察时约 17 米。|
|F.Window、F.S3|100:18:01 起|舷窗镜头第 73 帧对准 [100:18:04 的通话](https://apollojournals.org/afj/ap11fj/17day5-undock-doi.html#1001804)。先让观众听到 Eagle 展翅，再留出观察支腿和照明的时间。|
|F.Inverted、F.Goodbye|100:37:30 左右及 100:38:55 左右|参考 [AS11‑37‑5444 等舷窗照片及通话](https://apollojournals.org/afj/ap11fj/17day5-undock-doi.html#1003731)。改变两船和月平线相对方向，避免重复同一地貌。|
|F.Depart|100:39:52.9 到约 100:40:01.9|服务舱沿负 X 分离。采用[飞后轨迹分析 TRW 表 7.2](https://ntrs.nasa.gov/api/citations/19700014995/downloads/19700014995.pdf#page=15)的约 9 秒和 2.6 ft/s。任务报告表格和正文、SP‑4029 有不同数值。这里采用同一组飞后轨道解，不把几组点火时长相加。|

[formation_nav.py](../formation_nav.py) 与 [check_formation.py](../check_formation.py) 分别求解析相对运动和独立数值积分。线性化近圆轨道解与二体解在 20 分钟后相差约 0.06 米，用于检查短时运动方向与数量级。真实月球重力场非均匀，机动轴向也有不确定性。

### 地貌和日照

使用[任务报告表 7‑II](https://www.nasa.gov/wp-content/uploads/static/apollo50th/pdf/A11_MissionReport.pdf#page=117)中解锁和分离节点的经纬度、高度，分别约为 116.21°E、1.11°N、62.9 海里，以及 31.86°E、0.99°N、62.7 海里。[sectors.py](../sectors.py)、[mare.py](../mare.py) 使用[轨道激光与立体影像融合 DEM，SLDEM2015](https://imbrium.mit.edu/DATA/SLDEM2015/TILES/FLOAT_IMG/) 与 [LROC WAC 反射率产品](https://data.lroc.im-ldi.com/lroc/view_rdr/WAC_HAPKE)。F.Goodbye 的近处地表采样到每度 512 点，其他区域按投影密度取样。没有给每个镜头重复贴同一张月球照片。

[sunlight.py](../sunlight.py) 使用近似太阳星历和 [JPL 月球自转参数](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/pck00011.tpc)，解锁和分离附近太阳高度约为 78° 和 18°。月壤明暗随入射方向与观察方向改变，采用 [Lunar Lambert](https://isis.astrogeology.usgs.gov/8.1.0/Object/Developer/class_isis_1_1_lunar_lambert.html) 型近似。太阳方向、区域经纬度、反射强弱分别求解。本片的简化星历不具备导航精度。
