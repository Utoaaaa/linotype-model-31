# 第二段 b 工作單：照片比對三輪、可疑點查證、收尾

2026-12-23。基準是提交 `ed6e39a`（整機檔 `build/p6/work.blend`）。先讀第 0 節與自己那一節。
`docs/segment2.md` 0.2–0.4 的規矩仍然有效；本文件補充與更正，兩者不同時以本文件為準。

## 0. 共同

### 0.1 要交什麼

1. **先查證自己那一節的「可疑點」**：由另一位審查員唯讀掃描得到，不保證都對。逐條查證；成立就改，不成立寫一句理由。結果寫進自己的 `docs/modules/<nn>.md`「可疑點處理」一節（一條一行）。
2. **照片比對三輪**：每輪 ≥ 10 個差異、附量到的數字 → 改模型 → 重新算圖 → 下一輪。第三輪結束時不可有未處理的 major（major＝缺機構、比例明顯錯、動作錯；不可寫 accepted）。
   紀錄檔 `verification/compare/s<階段>_r<輪>_<機構>.json`，格式見 `tools/compare.py` 開頭與已有的 `s2_r1_00.json`。階段編號：09 → 3；01、02、03 → 4；04–08 → 5；10 → 6；11 → 7。
   同一句話在不同輪重複出現只算一次；沒有真的看過並排圖就不要簽名（`--viewed`）。
3. 改完之後 0.2 全部重跑（selfcheck、整機互穿掃描、unbuild、油孔），數字要是自己實際跑出來的。

### 0.2 量照片的方法（新工具）

- **原掃描**比 PDF 裡的圖清楚得多：`zsh tools/scan.sh <代號> <PDF 頁碼…>` → `research/refimg/scan/<代號>/pNNN.jpg`；裁切放大 `zsh tools/scan.sh c51b 129 700x500+400+100 2`。
  代號 ep31、line49、ep32、ep5、c51a（PDF 頁＝印刷頁 +10）、c51b（印刷頁 −233）、c52（印刷頁 80 以後 +18，更前面 +12）。
- EP31 各圖與 LINE49 正面照的高解析版：`research/refimg/ep31_hi/`（Fig. 1 p008、2 p010、3+4 p012、5 p014、6 p016、7 p018r、8 p020、9 p022、10 p024r、11 p026、12 p028、13 p030）、`line49_hi/p004.jpg`。
- 視角 `photo_h1、h5、h6、h7、h9、h10、h11、h12、h49` 已解出相機，可以量尺寸；`h2` 只是概略，只能並排看。`h7`（Fig. 7，由後上方俯拍）±.5 吋；`h1` 在拱架與立柱附近偏高約 2.9 吋、偏右 1–2 吋，只能看形狀。
  **Fig. 10 的字模庫在換庫位置**（升起、拉出），別拿來量工作位置；EP31 各圖是裝配中的機器，姿態各不相同。
- 看暗部：把照片裁 ×3–×9 再拉亮（`curves=all='0/0 0.12/0.35 0.3/0.7 0.6/0.95 1/1'`），同一範圍的模型圖並排。這一步抓到的錯最多。
- 量座標：`$BP tools/photo_xyz.py meet h9:u,v h11:u,v`（兩張照片交會，**看殘差**）；只有一張時先說明在哪個平面 `… h9 at y=-16.2 610,700`。`$BP tools/photo_draw.py h12 x0,y0,w,h out.jpg "l:x,y,z;x,y,z:cyan" "c:x:X,Y,Z:半徑:red"` 把模型座標畫回照片。
- 算圖：`blender -t 3 -b build/<tag>/work.blend --python-exit-code 1 --python tools/shots.py -- "photo_h9;photo_h11:02.FR_Arch;v:眼x,y,z:目標x,y,z:焦距:群組" 新的輸出目錄`（冒號後可以只算某些群組或零件前綴；每次用新的目錄）。
- 兩張照片互相矛盾、或相機解出來的主點跑到圖外時，先懷疑「我認錯零件了」，不要硬調尺寸。

### 0.3 優先順序

Model 31 原廠照片（EP31、LINE49）＞ 目錄圖版（C51、C52）＞ 博物館照片。四角齊行裝置、吊鏈、外加馬達、鼓風機是選配，不算差異。
矛盾 23：Fig. 1 兩支凸輪軸支架比模型開 1–2 吋，與第二升降臂軸 B-223 的目錄長 23⅛ 吋衝突，維持目錄的位置，不要自己改。

### 0.4 EP31 圖中編號 → 名稱（看圖時用）

- Fig. 1：1 Distributor Shifter Lever Hub、2 Mold Gear Arm、3 方形小齒輪、4 Shifter Lever Spring、5 其螺絲、6 左支架、7 Pot、8 Pot Lever、9 溫控繼電器／開關盒（在 Mold Gear Arm 上）、10 下軸、12／16 齊行與夾口閉合彈簧、13／15 插釘、14 First Elevator Lever、17／21 油脂杯與管、18 軸、19 Driving Shaft、20 右支架、22 軸環、23 Automatic Stop Forked Lever、24 Delivery Lever Cam Roll Arm、25 Vertical Starting Lever、26 Bracket Cap、27 Elevator Transfer Cam Roll Lever、28 Tie Rod、29 Delivery Air Cushion Cylinder、30 Pot Pump Spring Lever、31 Pot Pump Bracket Support Bracket、32 Pot Pump Bracket。
- Fig. 2：1 立柱支承凸台、2 Justification Lever、3 Mold Gear Arm Support、4／5 控制電纜、6 彈簧、7 Pot、8 Pot Pump Safety Stop Rod、9 Pot Balancing Spring、10 柱、12 Mold Cam Lever、13 Pump Lever Stop Lever Bracket、14 Mold Cam Lever Handle、15 Pot Pump Lever、16 Stop Levers、17 Spaceband Lever、18 Elevator Transfer Lever、19 Stud Support、20 Pump Safety Stop Lever、21 Operating Lever、22 托架、23 Vise Locking Stud R.H.、24 Delivery Lever、25 Ejector Blade Controller、26 Link Lift、27 Link Rod、28 Lift Guide、29 Back Mold Wiper、30 Starting/Stopping Lever Bracket、31 該桿、32 Connecting Rod、33 Vise Automatic Stop Connecting Bar、34 Ejector Blade Controller Lever＋Bracket、35 Spring Hook、36 Vise、37 Pot Leg Bushings、38 Vise Balance Spring、39 Vise Closing Lever。
- Fig. 3：1 Second Elevator Cam Roll、2 Cam Lever、3 Adjusting Spring/Bolt、4 Starting Spring/Bolt、5 Ejector Lever Link、6 Safety Pawl、7 Ejector Lever、8 Second Elevator Lever。Fig. 4：2 shoe、3 Pump Lever Retaining Rod、4 螺絲、5 螺帽、6 間隙 ⅛ 吋以下。
- Fig. 5：1 Spaceband Buffer、2 Knife Block、3 Galley Slug Adjuster、4 Knife Wiper Bar Rod、5 Keyboard Stop、6／17 Galley Brackets、7 Ejector Blade Scale Bar、8 Ejector Controller Lever、9 Pump Spring Adjusting Hook、10 Slug Lever、11 Knife Wiper Bar Link、12 First Elevator Slide Link、13 First Elevator Slide、14 Slug Lever Operating Arm Shaft Bracket、15 Vise Closing Lever、16 L.H. Wedge Spring、18 下導座油杯、19／22 Mold Disk Guides 下／上、20 Mold Disk、21 Mold Disk Pinion、23 Wedge Bracket、24 gibs、25／27 Vise Locking Screws、26 First Elevator Slide Filling Piece、28 Knife Wiper Operating Lever、29 Elevator Transfer Slide、30 Line Stop Transfer Rod Cover、31 Finger、32 Quad Box、33 Spaceband Instruction Plate、34 Second Elevator Guide lower、35 Auxiliary Line Safety Rod、36 Electric Light Holder Bracket、38 夾口調整條。
- Fig. 6：1 Distributor、2 Clutch Lever/Spring、3 Distributor Screw Guard Lever、4／23 其操作桿、5 Channel Entrance Brackets、6 Link、7 Intermediate Shaft、8 升降軸連接軸＋萬向接頭、9 Driving Pulley and Guard、10 Friction Clutch、11 Coupling、12 Distributor Bracket Support、13 Mouthpiece Temperature Control Box、14 鍵盤樞軸螺絲、15 Copy Hooks、16 Counterbalance Spring、17 Assembling Elevator Lever/Shaft、18 Crank Shaft Bracket、19／20 油脂杯、21 Handle（定位＝垂直；Figs. 9、12 看到的是手把朝下）、22 Intermediate Shaft Bushing Bracket、24 Front Guide Holder Bracket R.H.、25 Distributor Bracket（拱架）。
- Fig. 7：1 長鍵桿框架、2／11 Escapement Lever Locking Shaft Operating Links、3／8 Matrix Guard Levers、4／5 Spring Drums、6／7／14／16 Stop Pawl 機構、9 Stop Lever、10 Link Top Support、12／18 Matrix Guard Supports、13 Shaft、15 Magazine Frame (Lower)、17 Elevating Shaft。
- Fig. 8：1 下庫框、2 側塊、3／22 導引托架、5 槽道入口托架、6 Stop Shoe、7 Stop Pawl、8 Rack、9 Elevating Shaft Bracket、10 Gear Segment、11 Gear Cover、14 Tie Rod/Turnbuckle、15 Support Bracket、16 導銷、17 調整螺絲、18 Support、19 Elevating Shaft、23 偏心滾輪、24 庫框導軌、25 調整銷與塊。
- Fig. 9：1／7 Matrix Guard Supports、2／6 導引托架的支架、3 Pi Stacker、4 組字器皮帶齒輪與輪、5 Face Plate、8 Spaceband Key Lever and Bracket、9 Cover Clips、10 Escapement Lever Guide Support、11 Automatic Matrix Guard。
- Fig. 10：1／2／3 升降連桿中、短、長、4 短連桿安全托架、5 左前導引托架、6 下軸與手柄、8 字體指示托架、9 指示桿與托架、10 Second Elevator Lever、11 Second Elevator、12 Shifter Lever、13 Shifter Slide Latch、14 Shifter Slide。
- Fig. 11：1 Channel Entrance、2／4 Matrix Tray Brackets、3 Matrix Tray、5 板、6 組字器皮帶齒輪護罩、7 Distributor Driving Pulley、8 Sorts Box Bracket、9 Pi Stacker Tube、10／11 其夾座、12 上雜字滑槽。
- Fig. 12：1 Idler、2 Tension Pulley、3 Matrix Delivery Belt、4 Assembler Slide Return Spring（＋面板架護蓋）、5 Slide Stop、6 Keyboard Locking Screw、7 Chute Finger、8 Assembler Entrance、9 Stationary Front Guide Holder、10 Assembler Entrance Cover。
- Fig. 13（拆下的零件）：1 Knife Wiper Bar、2／3 Vise Automatic Stop Rod/Spring、4／5 Mold Disk Slide Safety Stop Link/Bracket、6 Bushing Bracket、7／8 Frame Brackets R.H./L.H.、9 夾口調整條、10／11 齒輪護罩與板、12 Auxiliary Line Safety Rod、13 Spacer、14 Escapement Lever Cover、15 Pot Balancing Spring Base、16／17 庫框導軌壓條。

### 0.5 主控這次改了什麼

| 項目 | 內容 | 影響 |
|---|---|---|
| 拱架左腳 | 依 Figs. 7、11 重做：腳板 X 5.95–16.5、Z 39.8–47.4（右下有缺口）、後面 Y .95；兩片水平三角肋 Z 42.2、46.7，尖端 X 13、後端 Y 4.15；腿外板後緣在 Z 41.3–47.65 突出到 Y 4.15；左腿加後翼板 X 6.05–7.70、Y 2.65–3.15、Z ≥ 49.8（`FR.FOOT_L`、`FOOT_RIB`、`LEG_R_L`） | B（#31）、F |
| 拱架橫腹板 | 下緣 Z 46.95 平直；右腳由 X 26.8 開始 | F |
| 左腿外板 | 四個孔 `FR.LEG_HOLES`；另有兩個齊平的銷端 `FR.LEG_PLUGS` 屬腿內側的庫框承接件 | F |
| #12 | 立鰭 `FR.FIN12` X 31.25–31.90、螺絲 `FR.FIN_SCREW`；橫耳降低，一支 3/8 六角螺栓；右前托架的四個鎖點改在拱架橫板前面 `FR.BRK24`（約定表 42） | F |
| 立柱右後翼 | X 到 16.55、Z 39.95–47.25（`FR.WING`） | D、F |
| 疊字器、軟管、雜字盒 | `m12_fittings.py` 完成 | F、G、E |
| 分類器皮帶 | 走外槽 `P.BELT_RUN_X`；疊字器環輪 `PI_*` | A、E |

---

## A. 傳動（10）

**可疑點**
1. m10:1248 DR_StopLeverSpringScrew 用 .125×.6875；G-119 在 C52 印刷 p.143 是 6-48 × ¼（m06:534 的同料號也用 ¼）。長度差很多，掛彈簧的方式可能要改；bom 10:113 的尺寸與等級一起改。
2. m10:269 `LATCH_AZ, t1, r1… = 146.5, 148.0, 6.40…` 寫死；t1 是泵行程終點，應取自 `kin.moves("pump")`；6.40 介於凸輪 7 的面 6.14 與鍋凸輪緣 6.44 之間。m06:760–761 又抄了一次 −4.70／−4.45／−4.42／6.412。請改成 m10 匯出常數、m06 import，並加 assert。
3. docs/modules/10.md:29 過時（BB-210 現在壓 C-807）；:74 帶半徑 8.15 → 8.10（m08:642、850 的註解也是）。
4. bom 10:122 C-807 等級 B，文件寫 C；10:93 C-1402 等級 A，文件寫 B——以證據為準統一。
5. m10:1026 `VA_STUD` 沒用到；:387、671、1412 沒用到的變數；:1098 的 `A.out` 可刪；4.0625/2 在 616、619 重複；`solve()`（704）二分法沒有檢查端點異號。
6. 用途待確認：E-100／F-463 給 C-807（C52 印刷 p.101、136）、C-87 數量 2、D-31 三支當推桿凸輪螺絲、G-152 離合器臂螺絲。看目錄頁影像後在備註寫明「目錄這樣標」或「推定」。

**照片差異（起點，至少再自己找到每輪 10 個）**
- 馬達在 Fig. 11 是主驅動輪旁、有銘牌的深色圓筒：量軸心、外徑、長度，和 C52 的馬達頁比對。
- Fig. 9 的分類器雙槽輪讀得 X 34.7／35.04，比模型右 .17：中央 X 道不動，記成 accepted 並寫原因。
- Fig. 6 的 9 號皮帶輪護罩、10 號摩擦離合器、11 號聯軸器、22 號軸承座；Fig. 11 的 6 號組字器皮帶齒輪護罩（Fig. 13 的 10、11 號：護罩與板）——模型沒有護罩的請補。
- 潤滑手冊第 87 點屬於你。

**未完成**：中間軸承座組、馬達蓋、皮帶鉤、傘齒輪護罩；`release(.29)` 時彈簧 shape key 無法覆寫（說明清楚即可）。30 em 停機桿上的模盤安全滑片不做，列入偏離。

## B. 鑄造（06）

**可疑點**
1. bom 06:82–84、86 寫 B，文件寫 C；06:79 F-7282 寫 A 但寬度是估的；:85 寫 A 但頭高沒照。
2. docs/modules/06.md:16、70 CA_Screw 62 → 70。
3. bom 06:97 要寫明：C52 印刷 p.80 的軟管 F-7224 通到坩堝恆溫器，模型接到控制盒（s5r3-06-09 標了 fixed，不對：改 open 或真的改接）。
4. 泵桿扣件的翻下姿態（m06:760–808）只有數字，沒有姿態函式也沒有檢查：提供 `latch(down)` 覆寫函式並自己跑一次互穿。
5. m06:571 沒說明的肋、:553 `well` 重複賦值、:1044 以序號 6 取件。

**照片差異**
- **#31 泵托架支座**：Fig. 7 看得到它的板邊貼在拱架左腿外面、一直到腿的後緣（X 5.25–5.95、Y 到約 4.15、Z 41.3–47.3，下端圓角），六角螺栓頭在 (X ≈ 4.7, Y ≈ 4, Z ≈ 46.7)；Fig. 1 看得到它往外、往前收成三角形的板（31 號）。模型是 Y .4 一條直列四支螺栓的窄板。請照新的左腳重做成 2 × 2 螺栓的板，螺栓不可穿到腿後緣外面。
- 鍋蓋 F-3640 前緣是方的、高過鍋口；L 形蓋 F-3639 有橫軌；鍋套蓋有提把（C52 印刷 p.80）。
- Fig. 4 的 3 號 Pump Lever Retaining Rod（靴 2、螺絲 4、螺帽 5、間隙 ⅛）與 Fig. 2 的 6 號彈簧有沒有做？
- 底座後方兩支彈簧（Fig. 1）：下端的杯座低得多，接近底座下緣。
- 第三輪的比對圖 B 只看過第 1 張：重算之後全部看過再簽。

## C. 夾口、齊行、推出（05、07）

**照片差異（major 先做）**
1. **夾口架**（Fig. 5、LINE49）：左側開放，看得到模盤齒圈（21 號小齒輪、19／22 號導座）與各桿；右側是大型刀座（2 號：刻度盤、圓筒、法蘭）與 3 號 Galley Slug Adjuster。模型是封閉的開槽平板、刀座太小。
2. 出條盤與托架（6、17 號）、左下的 Metal Pan（EP31 有這個名稱）、4／11／28 號刀擦桿組、12 號 Auxiliary Line Safety Rod（Fig. 13；C52 的 E-3796／E-3866／I-5895，兩支 I-2131 端子螺絲，屬於你）。
3. Fig. 5 右側夾口鎖柱軸心讀得 h5 (1238.5, 862)、h49 ≈ (800.8, 1137.2)：博物館機的位置（Y −27.48）不適用原廠機，請用 `meet` 重解（大約 Y −24、Z 33.7）。
4. Fig. 13 的 2、3 號安全停機桿與彈簧、4、5 號模滑座安全止動連桿與托架。

**未完成**：右刀矮肋兩個小孔、滑座壓條；選片手柄扳到其他齒位、右刀滑座走到 45 點時的間隙沒有驗證——請各擺一次姿態跑互穿。

## D. 傳送、移轉（04、08）

**可疑點（標 A 級卻沒照目錄尺寸的先查）**
1. m04:287、309 B-295（目錄 ½-12 × 1½；程式 .375×1.05／.62）；:587 G-716（3/8-16 × 1；.3125×.75）；:669 BB-175（3/8-16 × 1½；.3125×1.0）；:708–709 E-88（3/8 × 1 5/16；.92／1.58）；:377 C-93 螺帽（厚 1/8、對邊 ½；.21／.56）；m08:765 G-190（1/16 × 9/32；.045×.16）；m08:760 柱塞與 bom 08:70。
   放不下目錄尺寸＝周圍的座做小了，先改座；真的不行再寫明原因並降級。
2. bom 08:16、20 是 A 但沒有頁碼。
3. 寫死的時刻：m04:26、416、517、529、549、611–612；m08:270、382、398、475、561、756、813、858 → 取自 `K.TR.STEP`、`timing.csv`。
4. m04:112–118 `_clear` 失敗時安靜返回 → 改成丟出錯誤。
5. 寫死的絕對座標：m04:398、401；m08:184–186、220、222、340–341、358、499–523；以序號取軸承：m04:389、728；m08:529–530（X 10.1 對 `FR.FE_BRG` 10.15）。
6. m08:396 B-100 .880 → .79 沒說明；m08:479、488 宣告接觸但有間隙；STOP_TAIL 6.90 的等級。
7. RE_IntermediatePawl（m08:469）沒有動作：查它在實機做什麼；若只是擺著，就補動作或刪掉（spec 不准裝飾用零件）。
8. 父零件：DL_Pawl／PawlSpring／SlideStop、DL_Link、RE_SELowerGuide／AdjustPlate、RE_SESafetyPawl、RE_ReleasingLever；RE_Screw／DL_Screw 混在一列的料號拆開。
9. bom 04:36 軸 14 → 18.3；docs/modules/04.md 的 pawl 軸 9.52、DL_Screw 23；S034／S039 引用錯（bom 04:44、56，docs 09:25）；F-6195 四個的依據。

**照片差異（major 先做）**
1. **第一升降滑座**（Fig. 5 的 13 號、LINE49）：由頭部一路到夾口架下方的一件長鑄件，中段有長圓形凹槽（照片讀值比博物館機高 .38 吋：TL (835.4,1000.3)、TR (985.7,1000.3)、BL (836.5,1067)），下段有窗；模型只有短頭。26 號 Filling Piece、24 號壓條、12 號連桿一起看。
2. **移轉桿護罩 E-4453**（Fig. 5 的 30 號、LINE49、C51-2 印刷 p.264–265）：改由你做。它用鉸銷 E-4455、螺絲 I-2338 裝在護板 E-4454（你的 RE_LineStopGuard）上；右段較深、中間有斜的轉折。物件名稱改 `RE_LineStopCover`，bom 列由 11 移到 08（我會刪掉 `FR_CoverSlide`）。目前那件是我的薄殼，懸空沒有鎖住。
3. 傳送桿滾子（Fig. 1 的 24 號）Z ≈ 26，模型 28.13；傳送桿軸 Fig. 5 讀得 (6.12…6.27, 25.35)，模型 (5.60, 25.60)。看 C51-2 印刷 p.259 的桿 B-327／908 的彎折（`research/refimg/scan/c51b/p026.jpg`）再判斷是滾子臂方向錯還是照片誤差；軸位是中央常數，要改寫在回報裡。
4. 空氣緩衝筒（Fig. 1 的 29 號）在立柱後壁大窗旁，後壁的窗由我開，請給我你量到的位置。
5. 面板中段（Fig. 5）：弧形護片、鏤空的框；模型是平的封閉板。
6. 31 號手指、32 號 Quad Box、33 號說明牌、34 號下導座、36 號燈座托架與 5 號 Keyboard Stop。

## E. 分類（09）

**可疑點**
1. `T_DOWN` .117 只有 .003 秒餘裕、是調出來的：改由 `W._dist` 算出（m09:414）。
2. m09:902–904 的補償還是舊扇形（第 90 槽最大 .068）；m09:863 間隙小於 BEND_GAP 時安靜地取中間值（.011 < .018）→ 改成報錯或寫明。
3. m09:1227 `if … in A.bom`；與 m10 重複的皮帶常數（985、1070–1077、1139）→ import；寫死的時刻 474、525、641。
4. DI_PartitionScrew .138 對 8-32 × 13/16；D-2172 的名稱是煞車螺絲；bom 09:79 高 7 → 14、:19 軸 8 → 6.47、:55、56。
5. 彈簧圈數慣例（711、1166、1186 與其他不同）；DI_PartitionBar／Strip／TrayRivet 的父零件；沒用到的程式 219–221、284／295、990、1010、1262–1264。

**照片差異**：槽道入口托架（Fig. 6 的 5 號，字模庫後面一大片有圓孔的板；EP31 說鎖在拱架上，每側 1 支 3/8 fil 1⅛、1 支 3/8 fil ¾、2 支 5/16 × 1¼ 銷——EP5）；分配螺桿護罩的操作桿 3、4、23 與連桿 6；Fig. 11 的字模盤托架 2、4 與盤 3；Fig. 6 的離合器桿與彈簧。托架本體算 E，和字模庫的配合由 F 核對。

## F. 字模庫、鍵盤（01、02）

**1. 右前導引托架 #24 重做（約定表 42；先做這件，G 與主控都等它）**
- 現在的位置偏右約 1 吋、形狀錯。照片（Fig. 6 × Fig. 11 交會）：側板外面 X 31.25（貼 #12 立鰭左面 `FR.FIN12[0]`）、罩的外面 X ≈ 32.2（螺絲 (32.20, −16.78, 53.13)、(32.19, −16.39, 52.08)；罩最前 (32.05, −17.63, 53.3)）。**罩是空心的**，前壁圓弧往左包到 X ≈ 29.9，前面有開口：開口下緣 (30.64, −16.03, 51.60)–(31.85, −15.97, 51.56)。軟管由罩裡穿過，軟管不動。
- 外形用 Fig. 6 在新的深度**重新投影**，不要把舊的平移。罩 X 32.2 的 (Y, Z)：(−17.28,53.81) (−17.71,53.10) (−17.19,52.08) (−16.23,51.08) (−15.30,49.91) … 上後緣 (−11.91,58.09) (−11.40,58.17) (−10.54,57.56) (−9.63,56.49)。
  側板 X 31.25：後緣 (−9.19,55.99) … (−2.73,48.22) (−2.33,47.57) (−2.27,45.77) (−1.90,45.02)，弧 (−2.28,43.58) (−2.73,42.59)；下緣 (−6.41,44.72) … (−12.81,44.49)；前緣 (−13.33,44.62) (−13.43,46.40) (−14.80,48.04) (−15.53,49.23)，缺口 (−15.22,49.59)。
  D 形窗：(−11.20,52.02) (−10.77,51.68) (−8.97,49.56) (−7.56,47.66) (−8.01,47.21) (−11.96,47.04) (−13.23,48.66) (−13.36,49.39) (−13.02,50.67)。
  孔 (−8.88,55.02)、(−9.86,53.88)；方形加工座 (−15.08,48.54) (−14.06,49.32) (−13.15,48.41) (−14.17,47.55)；長方形座 (−12.87,46.37)–(−8.26,44.65)；護板軸 13 中心 (−5.44, 45.27)、凸台半徑 .76–.85，桿 23 在它外面（下銷 (−3.48, 42.47) 接連桿 6）；螺絲 (−3.79,44.48)、(−2.75,44.51)（多半是鎖長鍵桿框架右托架 #7）。
- 罩後上方有一個小燈泡（Fig. 11 像素約 (483, 940)、Fig. 12 約 (1547, 202)）。
- 一起改：護板軸右端、凸台、油孔、橫臂；看 EP31 Fig. 8（p020，托架 22、3）與右側庫框導軌外面（X ≈ 30.2 @ s 9）、MG_GuardLever_002（X 28.95–29.19）。
- 驗收：罩內到軟管 ≥ .06；`photo_h12` 看不到罩後面的軟管（照片 y ≈ 534 處）；`photo_h9` 看得到整條軟管在前；`photo_h6`、`h11` 外形重合。

**2. 升降機構（major）**：Figs. 6、7、11。升降軸（17 號）左右各一個直徑約 6 吋、寬約 3.5 吋的彈簧筒（4、5 號），外緣有平帶與鎖環，端面是有一圈螺絲的圓蓋；中間是斜置的圓筒形軸殼，左右有圓角耳座與螺絲、上端有方形凸耳；7 號停止 pawl 與 6 號彈簧。模型是外露的齒輪齒條加兩個小卷筒、高約 5 吋。
   先用 h7 × h11 × h6 把兩個筒的軸心、直徑、寬、軸殼的軸線解出來，再改；平衡彈簧、蝸輪、齒輪、齒條要能照樣傳動（`gear` 比值不變）。C51-1 印刷 p.118–133。
**3. 庫框（major）**：Fig. 7 的 15 號是有深肋交叉成格的鑄鐵框；模型是平板加直條。
**4. 左側（major）**：Fig. 10 的升降連桿 1–3、安全托架 4、下軸與手柄 6、有弧形窗的左前托架 5、字體指示托架 8（四個刻度盤）、指示桿 9；LINE49 在拱架左腿旁有一支長的彎手柄。已解出：圓鈕面 ≈ (5.7, −11.0, 53.2)、側板螺絲 ≈ (7.3, −15.8, 53.2)（換庫位置）。拱架左腿外側的孔與銷端 `FR.LEG_HOLES`、`FR.LEG_PLUGS` 就是承接件的鎖點，`MG_SupportArm` 的樞軸照它放。
**5. 鍵盤**：鍵帽只有照片面積的一半左右；曲柄臂太粗、手把偏；曲柄定位＝垂直向下（Fig. 6 的 21 號；Figs. 9、12）；稿鉤 15、鍵盤鎖定螺絲（Fig. 12 的 6 號）、Keyboard Stop。

**可疑點**
1. S038 只講庫框本體，卻被六列引用（bom 01:38、47、48；bom 02:32、57、58）→ 改用新的 S049；S017（bom 01:34）、S016（bom 02:38、41、44、45）、S014（bom 01:23、46）也請核對引用內容。
2. 尺寸與模型不符：bom 02:13、19、23、25（17.5 → 15.64／16.0）、:18（1.1 → 1.504）、:36（3 → 2.4 方）；bom 01:37（17.5 → 16.0）、:51（.125 螺絲）；docs 01:16（.601–.694）、docs 02:40、44。
3. `SB_HOOK` m01:23 與 m03:1193 重複；寫死的座標 m02:359、530、645、713、736–741、825、842、m01:662–674；m01:817 `if name in A.items` 安靜略過；沒用到的 `BALL_A` m01:217、`SA` m02:19；沒有作用的程式 m01:277、448、m02:635。

## G. 組字（03）

**照片差異**
1. **組字入口蓋（major；Fig. 12 的 10 號）**：橫過庫口前面的寬深色長條，LINE49 看得到附兩個掛鉤；模型沒有。蓋的支座在 9 號 Stationary Front Guide Holder 的左邊（EP31）。
2. Fig. 12 的 1–9 逐一對照：惰輪、張力輪、皮帶、滑座回復彈簧與護蓋、滑座止擋、滑槽彈片、入口。
3. Fig. 9：4 號組字器皮帶齒輪與輪、8 號間隔楔橫桿與支架。
4. Fig. 5：4、1 號附近的 Spaceband Buffer、組字升降架手柄組；LINE49 的組字器正面。

**未完成**
- 間隔楔盒的扣片 D-192／193／194／239：C51-1 印刷 p.224 用原掃描放大（`zsh tools/scan.sh c51a 234 …`）應該看得清楚了；緩衝指 D-6389。
- 驅動軸承的油孔。
- 右導條背後懸空的那一段：我會把面板開口改小，改好通知你，在那之前先保留你的補肉。
- 盒固定螺絲因 DL_Pawl 佔位由 (10.35, 41.56) 移到 (9.25, 43.55)：先查 LMP Fig. 1-6、C51-1 p.224 的盒背板孔位，若型錄位置明確就請 D 讓位（寫在回報裡），否則列為偏離。

---

## 9. 編號與料號

- 新的搜尋紀錄：S048（形狀由圖判斷的 C 級件）、S049（鍵盤轉軸、護板軸與桿的料號）、S050（傳送彈簧鉤螺帽 DL_SpringHookNut，C51-2 印刷 p.258–259 查不到）。
- 需要看頁面影像才能標 B 以上的新料號：寫在回報裡（料號、印刷頁碼、頁面上的名稱與尺寸），主控核對後加入 `pn_verified.csv`。
