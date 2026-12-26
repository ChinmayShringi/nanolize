# Eagle 的舱底和着陆雷达

## 同一架飞行器，两种天线姿态

原来的 [共用装配](../../kit/shared.py#L1191) 把着陆雷达外壳放在机体局部坐标 (0.74, 0.97, 1.32) m，天线板约在 (0.77, 0.99, 1.14) m。沿用一种固定姿态，外壳厚 0.35 m。D、F、G 和 J 又各自加上了托盘、轴架和隔热层。因此只移动一块浅色面板，会留下悬空的零件。

[NASA TN D‑6849 表 I](https://www.apollojournals.org/alsj/tnd6849-LM-landingRendezvousRadar.pdf#page=5) 给出的天线组件外廓是 20.0 × 24.6 × 6.5 英寸。[LM‑5 的 Luminary 99 初装常数](https://www.ibiblio.org/apollo/Documents/padload_11_lm.pdf#page=8) 在八进制地址 2522–2525 给出两个位置。第一档 23°57.02′，第二档 0°2.94′。另一个校准角分别为 5°52.883′ 和 5°49.23′。核对转向时参考 [Covelli 1969 年 7 月 9 日备忘录 95](https://www.ibiblio.org/apollo/Documents/LUM95_text.pdf) 和 [R‑567 §5.3](https://www.ibiblio.org/apollo/NARA-SW/R-567-sec5-rev8-5.3.pdf#page=79)，注意天线到导航基座的变换次序和符号。

[radar.py](../radar.py) 在 D、F 和 G.S1 使用第一档，在 I 的三个舱外视角和 J 的外景使用第二档。天线在两组镜头之间已转位。模型用开槽波导、介质面、转轴、支承和固定隔热板分组，转轴两侧的叉架保持在下降级上。槽数、螺钉和线束细节属视觉近似。舱内和封闭整流罩内部未见的部件不用于作尺寸判断。

## 四个方向的照片约束

[AS11‑44‑6574](https://images-assets.nasa.gov/image/AS11-44-6574/AS11-44-6574~orig.jpg) 从梯子侧看到天线背部。[6580](https://apollojournals.org/alsj/a11/AS11-44-6580HR.jpg)、[6582](https://apollojournals.org/alsj/a11/AS11-44-6582HR.jpg)、[6583](https://apollojournals.org/alsj/a11/AS11-44-6583HR.jpg) 则能分清两个矩形。外侧有条纹的是天线。离喷管近的浅色板有两根吊杆。[AS11‑40‑5927 的照片说明](https://apollojournals.org/alsj/a11/images11.html#5927) 明确指出它用于保护着陆雷达免受发动机热辐射。

[fit_radar.py](../fit_radar.py) 只用四个脚垫和喷管口估计每张照片的视向、焦距、相对距离和主点。然后才引入天线和挡板的手工标记。在这几张裁切图上，天线中心的坐标均方根残差从 23.51 px 降至 1.78 px。斜向悬挂的隔热板用另三张图的四角单独拟合，中心约为 (0.752, 0.886, 0.760) m，宽高约 0.60 × 0.39 m。投影误差与本次裁切和缩放有关，不能直接换算成装配公差。

[check_radar.py](../check_radar.py) 在 D.S5、F.S3、G.S1 和 J.S3 每景检查 49 个摆角。第一版支架和轴套干涉，改为外伸后上折的支架。调整后天线扫过的三角网格与周围被测网格无相交，天线最低点约为 0.917 m。给外径预留到半径 0.759 m、假设喷管在 1.10 m 力臂上扫过 6°，隔热板仍有约 0.188 m 的径向裕度。这个包络是检查假设。探针、地面和受载着陆腿另行核验。

```bash
python3 refine/fit_radar.py
blender -b --factory-startup --disable-autoexec --python-exit-code 1 \
  -P refine/check_radar.py -- out/refine/qa/radC.json \
  out/refine/bake/build/D.S5 out/refine/bake/build/F.S3 \
  out/refine/bake/build/G.S1 out/refine/bake/build/J.S3
```
