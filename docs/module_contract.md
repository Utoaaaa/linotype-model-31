# 機構模組共用約定（module contract）

給每一個機構建模者（人或 Agent）。`spec.md` 是最高依據；本文件規定「怎麼做、接在哪裡、怎麼算做完」。
字模與間隔楔已定案的時刻、位置、淨空，以及從原廠圖讀出的重點，另見 `docs/module_facts.md`（先讀共用段與自己那一段）。
數字與程式衝突時，以 `linotype/params.py`、`linotype/kin.py`、`linotype/path.py`、`linotype/demo.py`、`timing.csv` 為準，並在回報中指出衝突。

## 1. 目標與不可違反的規則

1. 優先順序：機構正確 > 尺寸比例 > 零件完整度 > 畫面。**不可做裝飾用假零件**：每一件都要能說出功能、裝在哪裡、怎麼固定。
2. 尺寸與外形先查 `research/`（第 9 節列出每個機構的圖頁）。查得到就照做；查不到就取合理值，並在 BOM 標 C 級、寫搜尋紀錄編號（`research/search_log.md` 已有的 Sxxx／Txx）。**不可捏造來源**。
3. 名稱、數量一律照 `parts.csv`（由 `bom/*.csv` 產生）。發現清單有錯（數量、尺寸、父零件、漏件、多件），改**自己的** `bom/<nn>_*.csv` 那一列並在回報中說明理由；不可為了通過檢查而刪掉該做的零件。
4. 只能編輯：自己的 `linotype/mNN_*.py`、自己的 `bom/NN_*.csv`、`docs/modules/NN.md`。中央檔案（params、kin、path、demo、asm、geom、lines、build、tools、checks、timing.csv）、別人的模組、`spec.md` 都不要改；需要改就寫在回報「需要主控處理」一節，附上建議的數值與理由。
5. 七個人在同一個工作目錄同時寫：不要 git commit／stash／checkout／reset／切換分支、不要 `rm -rf`、不要動別人的檔案、不要停止不是自己啟動的程式（這台機器上還有使用者其他專案的 Blender 在跑）。不要下載、安裝任何東西，不要連外部網站。不要再開其他 agent。
6. 建立或修改檔案一律用 Edit／Write 工具，不要用 sed -i、heredoc、tee、python 寫檔。指令輸出要存檔時，重導向目標必須直接寫出 `/private/tmp/…` 的完整路徑（不可用變數，否則會被擋下）；build.py 的產出會自動放在 `build/<tag>/`。文件與註解用繁體中文（台灣用語），物件名稱用英文。
7. 沒有實際執行過的檢查，不可宣稱通過。做不到的事直接寫明，留給主控決定。寧可少做幾件並列出來，也不要用空方塊充數。

## 2. 環境與指令

- Blender 5.3.1，無頭執行，一律加 `timeout`。專案根目錄 `/Users/utoaaaa/Documents/Project/linotype-model-31`，以下指令都在根目錄執行。
- numpy 版 Python（不開 Blender）：`/Applications/Blender.app/Contents/Resources/5.3/python/bin/python3.13`，例如 `… -m linotype.kin`、`-m linotype.path`、`-m linotype.demo`（列出時刻表）。

```
# 建立並算圖（<tag> 用自己的代號；輸出在 build/<tag>/work.blend、build/<tag>/shots/）
timeout 600 blender -b --factory-startup --python-exit-code 1 --python build.py -- --only 11,06,LN --own 06 --tag b --shots g06,front --state cam=125
# 自訂視角：v:眼睛x,y,z:目標x,y,z:焦距mm:群組.群組（單位吋；多張用分號隔開）
… --shots "v:-30,-45,45:-4.7,-16,28:70:06.11;v:20,-30,30:0,-17,28:85:06"
# 干涉：自己的零件對全部零件；掃描時其他主控自動帶入示範流程的值
timeout 900 blender -b --factory-startup --python-exit-code 1 --python tools/collide.py -- --own 06 --focus 06 --cam 0:360:3 --kbd 0:8.5:0.1
# 自我檢查：清單、網格、銷接、彈簧、齒輪、轉軸、凸輪網格、懸空
timeout 600 blender -b --factory-startup --python-exit-code 1 --python tools/selfcheck.py -- --own 06
```

- `--only` 省略時會載入所有已存在的模組；`--own` 之外的模組建立失敗會自動略過（同時有好幾個人在寫）。開發時用 `--only` 只載入相鄰機構比較快；**交件前一定要用全部模組再跑一次**。
- 幾何有磁碟快取（輸入相同就不重算），多個行程可同時使用。**每個人同一時間只跑一個 Blender**（記憶體共 32 GB，七個人加上使用者自己的算圖）。機器同時有很多行程，指令可能比平常慢好幾倍：被 `timeout` 中斷不等於檢查失敗，縮小取樣或只載入相鄰機構再跑。
- 自己寫的小程式若用 `os._exit()` 結束，先 `sys.stdout.flush()`，否則看不到輸出。
- 看圖用 Read 開 jpg。原廠圖頁在 `research/raw/pages/`、照片在 `research/refimg/`（只供本機參考，不可複製到會提交的資料夾）。PDF 其他頁用 `osascript -l JavaScript tools/pdfpages.js <pdf> <輸出資料夾> <起頁> <訖頁> [寬度px]` 轉圖。

## 3. 座標、單位、主控變數

- 建模單位是**吋**，世界座標、**正常位置**（全部主控為 0）：X 向右（站在機器正面看）、Y 向後、Z 向上，原點在底座圓環中心的地面。寫入 Blender 時才換成 mm。
- 物件原點放在真實旋轉軸上（擺動、旋轉的零件），或主要安裝面、軸心（其他零件）。
- 旋轉方向：`rx` 正值把 +Y 轉向 +Z；`ry` 正值把 +Z 轉向 +X（**從正面看是順時針**）；`rz` 正值把 +X 轉向 +Y。
  `kin.py` 中沿 X 的軸用 (y, z) 平面 `rot`（角度同 rx）；沿 Y 的軸用 (x, z) 平面 `roty`（角度同 ry）。
- 主控變數與它們負責的動作：

| 主控 | 單位、範圍 | 誰掛在上面 |
|---|---|---|
| `cam` | 度，0–360 | 鑄造循環的一切：凸輪軸、驅動軸、離合器、各從動臂、齊行、鑄造、推出、移轉、第二升降、推桿、傳送滑座回位 |
| `kbd` | 秒，0–`schedule()["kbd_end"]`（8.48） | 按鍵到傳送：鍵、鍵盤凸輪、擒縱、組字升降架、傳送滑座送出、自動起動（停機掣子被推開、離合器接合） |
| `dist` | 秒，0–11.5 | 分類：抬升、推桿逐一補位、字模回庫 |
| `drive` | 秒＝影片時間 | 連續運轉：馬達、驅動輪、中間軸、皮帶、滾筒、組字器皮帶輪與齒輪、星輪、分類螺桿與其離合器 |

  會推動字模的連續運轉件，零相位固定如下（字模的動作已經照這個相位算好）：
  星輪 `ry = −2880·drive`，drive＝0 時第 0 臂指向 +X；三支分類螺桿 ∓1440·drive（度），drive＝0 時面向字模那一側的推面在 X = 7.77 + .5n。

- 動作曲線一律由 `timing.csv`（經 `kin.T(變數)`）、`path.py`、`demo.py` 的函數算出，**不可自己另外寫角度數字或時間關鍵影格**。取樣點要包含所有轉折：主凸輪用 `kin.knots("變數", …, step=1.0)`；kbd 用 `demo.schedule()` 的時刻與 `path.*_knots`。
- 示範流程的時刻表：`demo.schedule()`；掃描單一主控時其他主控的值：`demo.state(ms, v)`。
- `kbd` 與 `cam` 都會動的件（傳送滑座、傳送桿、停機掣子、停止桿、叉桿、離合器）：同一個通道直接 `A.drive` 兩次，第二次會自動加同軸座標架；kbd 段的終點加上 cam 段的起點要連續（cam 段從 0 位移開始算）。
  離合器脫開量：kbd 段＝`demo.clutch(kbd)`（1→0），cam 段＝`kin.T("clutch_release")`（358.4° 起 0→1）。

## 4. 模組寫法與 API

每個模組提供 `build(A)`（A 為 `linotype/asm.py` 的 `Asm`），範例看 `linotype/m11_frame.py`（鑄件、螺絲、軸承）與 `linotype/lines.py`（動作）。動手前先讀 `asm.py`、`geom.py` 的函式說明。重點：

- `A.add(零件名, 實體或[重疊實體…], at=原點, R=方向矩陣, parent=Item或名稱, mat=材質, bevel=倒角, cast=True|dict(fillet,round_,voxel), minus=[…])`。實體為世界座標、正常位置。
  鑄件用 `cast`（先聯集、再長鑄造圓角、最後切加工面）；機加工件用 `bevel`（預設 .012）。`parent` 省略＝用 BOM 的父零件；父零件還沒建立也可以先寫名稱。
  鑄件的距離場已改用較細的格距，做完會自動減面（95 % 的面離原形 ≤ .008 吋，見 `geom.reduce`）；不必自己調 `adaptivity`，也沒有 `keep` 參數了。
- `A.cut(零件, 刀具…)`、`A.fuse(零件, 實體…)`、`A.pad(零件, 完成面中心, 法向, 半徑或(寬,高), 深度)`：加工或加長**任何模組**的零件（含還沒建立的）。別的模組的鑄件只能用這三個動作加自己的凸台、座面與孔。
- `A.screw(零件, 直徑, 長, 承面點, 鎖入方向, head=, through=[…], into=, spot=)`：自動鑽過孔、攻牙孔。`A.pin(零件, 直徑, p0, p1, through=[…], bore=)`。`A.oil(零件, 表面點, 外法向)` 鑽油孔。
- `A.drive(item, 通道, 主控, 函數, 取樣點, extend=)`：通道 x y z（父座標位移，吋）、rx ry rz（繞自身軸，度）、`hide`。連續旋轉用 `extend=True` 並給兩個取樣點。
- `A.aim(item, b, pb, {主控: 取樣點})`：兩端銷接的連桿——原點放在父零件上的銷，另一端自動對準 b 上的點；連桿長度會被檢查，所以 b 的動作必須保持孔距（`kin.py` 的連桿都已解好）。
- `A.spring(零件, a, pa, b, pb, 平均直徑, 線徑, 圈數, {主控: 取樣點}, ends="hook|closed")`：兩端跟著零件走的彈簧，長度真的會變。
- 宣告（驗收程式靠它們量測，漏了會 FAIL）：
  - `A.turn(item, 軸向[, 軸上一點])`：每個有轉動驅動的零件（`A.aim` 的連桿不必宣告）。
  - `A.free(item, "理由")`：沒有固定轉軸的自由件（字模、間隔楔）。BOM 運動方式必須寫「自由件」，否則會報錯。
  - `A.joint(a, b, 點, "名稱")`：每個銷接（`aim` 會自動宣告自己那一端；連桿原點那一端若掛在會動的父零件上不必宣告）。
  - `A.gear(a, b, 齒數a, 齒數b, 節圓半徑a, 節圓半徑b, 軸向a, 軸向b, sense=-1, master=, when=, carrier=, na=, nb=)`：程式會由網格數齒；扇形齒輪用 na、nb 寫實際齒數；傘齒輪的半徑取齒面中段。
  - `A.cam(k, 凸輪零件, 滾子零件, 滾子半徑)`：由從動件（滾子）的模組宣告。滾子的原點要在它的軸心上；自轉用 `kin.spin(k, t)`。
  - `A.touch(零件a, 零件b, "理由", depth)`：只給**真的會接觸**的零件對；剛性件上限 .10 mm、橡膠皮革類 .60 mm。單純貼合（重疊 ≤ .02 mm）不必宣告。**不可用來掩蓋設計錯誤**。
  - `A.out` 不必再寫：拆出方向由程式依形狀推出（見第 8 節）；只有要轉彎才拿得出來的零件才寫 `A.route(零件, [(dx,dy,dz), …])`。
  - 軸承、軸套加屬性 `bearing=1`；操作桿、手柄、旋鈕加 `handle=1`（`A.add(..., handle=1)`）。
- 材質名稱見 `linotype/materials.py`。鑄鐵件預設 `CastIronPaint`；加工面要不同材質時用 `g.Mesh` 的 `m` 索引或拆成零件。
- 大量重複件（≥ 90 件）每件 ≤ 300 頂點，同形狀共用網格（同一個 Mesh 物件，用 `local=True` 放不同位置）；一般件 ≤ 3,000；大鑄件 ≤ 25,000（切削太多才會超過）。例外：`MG_Matrix` ≤ 1,200（字面凹字與側面印字；1,820 件共用 91 個網格）。
- 同心配合：軸 `inscribed`（`g.cyl`、`g.circle`）、孔 `circumscribed`（`g.hole`、`g.hcircle`），孔徑加 .002–.004 吋間隙；同一根軸上轉動的件之間留 ≥ .005 吋軸向間隙。
- 齒輪：`g.gear_profile`（漸開線，給 backlash）、`g.bevel_teeth`；嚙合相位要對好（不可互穿、不可分開），兩輪齒數比＝轉速比。

## 5. 空間分區（X 道、Y 道、Z 帶）

細節與推導在 `research/notes/07`（高度鏈）、`08`（剖面）、`09`（凸輪軸一帶）、`11`（機架拆件、三支長桿、間隔楔、第二升降連桿組）、`12`（起停與安全停機），常數在 `params.py` 與 `kin.py`。**筆記或本表與程式的數字不同時，以程式為準。**

- 主凸輪軸：軸心 (Y 11.0, Z 29.8)，X −18.95…9.95，直徑 3.25。十個凸輪的 X 範圍 `P.CAM_X`；滾子寬度＝該凸輪道寬各邊減 .08。支架 `BRK_L`、`BRK_R`。
- 凸輪一帶的窄道：`LANE_MCL`（鑄模凸輪桿，Y 4–6）、`LANE_EJ`（推出桿，Y 8–17）、`LANE_EJLINK`（推出連桿）、`LANE_SHOE`（推出回位片）、`LANE_SE`（第二升降長桿）、`LANE_FEAUX`（第一升降輔助桿）。各桿的本體必須留在自己的道內。
- 立柱前方三支長桿（由後往前）：`LANE_SBLEV` 間隔楔桿 Y −13.45…−12.95、`LANE_TRLEV` 移轉桿 Y −14.20…−13.70、`LANE_DLLEV` 傳送桿 Y −15.05…−14.45；它們掃過 X −7…10、Z 21–47，**這個區域（Y −15.4…−12.6）其他模組不可放東西**（例外：起動手柄的托架 50，見表 12）。
- 起停連接桿的通道：立柱左外側 X `ST.ROD_X`（1.83–2.25）、Z 22.41–22.92，由 Y −19 到 3.8，**留給 DR_StartRod 與 JU_VABar**。
- 面板架 `FR_FacePlate`：Y −16.20…−15.50；已開的窗：傳送槽 Z 40.20–41.14（X −11.3…13.2）、移轉／間隔楔槽 Z 46.62–47.40（X −10.6…10.0）、第二升降缺口 X −2.4…4.9 且 Z ≥ 46.62、組字升降架開口 X 5.7–10.7 Z 32.4–39.3；上緣 Z 50.2（X −8.1…−1.75）、X 11.45（`FR.FP_STEP`）以左其餘 47.9。左緣 X −11.10、右緣 27.52（`FP_X`）。
  **X 11.45 以右依 EP31 Fig. 9 重做（2026-12-23）**：全厚的面板只到傳送滑道上軌的頂緣（`SLOT_Z[1]` + .50 ＝ 41.64）；兩個耳座之間（X 11.5–19.7）另有退後的薄腹板（Y −15.95…−15.50）到 `FR.FP_TOP` 43.30，導引托架 J-4807 坐在它上面。原本的「鍵桿窗」不存在；兩個耳座 `FR.EARS`（鎖組字入口下板）、滑道 `SLOT_X`／`SLOT_Z`、下軌兩個凸耳 `LOBES`、右側大圓缺口 `CUT_O`／`CUT_R`（組字器皮帶由後面通過）、右腳 L 形凸墊 `PAD_Y`／`PAD_HOLES`（鎖滑座托架）、圓凸台 `FP_BOSS`、四個圓座 `SPOTS`，加工面 `RAIL_Y`；一律 import，不可寫死。這一段上緣以上（Z 43.3–47.9、X > 11.45）沒有面板，裝在那裡的零件要改鎖在別的件上。
  移轉桿的叉頭與連桿走在面板厚度內（Y −16.2…−15.7、X 1.3…10.2、Z 45.9…48.3），開口由 D 切。缺口、孔可自己用 `A.cut` 加，但不可切斷它。
- 字模行的平面 Y −17.0（`Y_L`），鑄模正面 Y −16.719（`Y_FACE`）。高度：組字 34.40、傳送 38.67、鑄造 33.48、移轉 46.47、分類箱 70.30、分類器梁 70.70。
- 間隔楔長楔的下端遠低於字模：靜止時比字模底低 2.90，所以各站的內部要淨空到：組字升降架 Z 31.50、傳送通道 Z 35.77、鑄造位置 Z 30.58、移轉通道 Z 43.57（通道寬 X 方向還要讓出右緣多出的 .0624）。耳底在字模底上方 1.260、耳頂 1.351。
- 夾口架（C 負責）：Y −17.67…−20.65（下部可到 −22），X −13.8…1.4，Z 13–32.8，夾口蓋頂 34.72。第一升降滑座（D）在它前面：滑座內面 Y −21.13、蓋板 −21.39…−21.67，導條中心 X −7.4／−2.2。
- 夾口架與鑄模之間（Y −17.6…−16.72）只有：夾口、修刀、模盤定位座、抵擋塊、第一升降夾板。
- 模盤：中心 (X −4.70, Z 28.3425)，外徑 14.0，厚度在鑄模正面後方 .46–1.76；鑄造時 Y_FACE 貼字模，開模後退 .625。
- 熔鉛鍋：X −11.2…1.8、Y −15…−1、Z 21–36；鍋腳 X −11.2…−9.6 與 .2…1.8（Y −15.2 樞軸）。
- **推出片窄道**：X .85–1.35、Z 25.5–31.2，由 Y −15 到 −4（片寬在 X 1.00–1.138、Z 25.84–30.84）。推出滑座的銷在 Z 30.60。模滑座（B）與模盤必須讓出這個通道；C 的推出零件不可超出 X .80–1.45（Y < −4 的部分）。模滑座本體在 X .3–2.2，立柱左面 X 2.30。
- 鍵盤：X 9.7–31.7（右端含滾筒齒輪與皮帶輪）、Y −26.8…−7.2、Z 21.4–47.8（含鍵桿束）；其上到字模庫下端是擒縱連桿區（Z 46–53，須低於入口下板 .35 吋以上）。
- 組字器：面板架前方 Y −18.6…−16.2，X 11.3–28.3，Z 32.7–49.8；背面傳動在 Y −15.4…−14.0（X ≥ 11）。間隔楔盒 X 7.50–11.30（`m03.SBX`），Z 41.5–47.3；落道中心 `W.SB_LANE` 11.195，滑槽前後桿 X 10.95–11.30、下端 Z ≈ 36.5。組字升降架 X 5.20–10.87（`P.ELEV_X`）。依據 `research/notes/14`。
- 字模庫：操作中的是最上層，下端上表面 `MAG_LO`（Y −14.66, Z 52.16），上端 `MAG_UP`（5.14, 67.91），傾角 38.5°；其餘三庫沿庫面法線往後下方每 2.5 吋一個。字模沿**傾斜的槽道方向**進出（`path.channel_walls`、`W.top_x`、`W.fall_x`）。
  **扇形是實測的，左右不對稱、槽距不相等**（`P.MAG_LO_X`、`research/notes/13`）：下端第 0 槽 X 11.58、第 90 槽 26.38，庫下緣 `P.MAG_EDGE_LO` 11.05–27.45、上緣 `P.MAG_EDGE_UP` 8.83–32.17；左緣斜 −5.2°、右緣 +12.0°。凡是用「等距」或「對稱」推算槽道位置的地方都要改成查表 `P.ch_x_lo(ch)`、`P.ch_x_up(ch)`。
- 分類器：梁中心面 Y 6.80（`Y_DIST`）；分類箱 X 3.9–9.1；螺桿位置 `SCREW_*`；離合器軸 `DIST_KNOB`（39.49, 5.10, 71.43）。拱架背面 `ARCH_BACK` Y 3.90，右腿 X 32.5–33.95。
- 機架拆件（`m11_frame.py`，依 EP31 步驟）：底座台面 Z 18.8、右臂頂面 Z 22.80；FR_Column（左）、FR_ElevSupport（#15）、FR_ElevBracketSupport（#18）、FR_DistSupport（#12）、FR_Arch（#25）、FR_FacePlate 是分開的鑄件，互相以螺栓鎖住。每件的座面、孔位常數都從 `m11_frame` import，不可寫死。左右彈簧座 `SPRING_AT`、`SPRING_SEAT`，孔半徑 1.42。

## 6. 傳動鏈（轉速、轉向、皮帶面；數值在 `params.py`）

正負號＝繞 +X（橫軸）或 +Y（前後軸）的右手方向。全部掛 `drive`，角度＝rpm×6×秒；凸輪軸與驅動軸掛 `cam`。

| 件 | 軸心 | 轉速 | 備註 |
|---|---|---|---|
| 馬達、21 齒小齒輪 | X 軸，`MOTOR_AXIS` (Y 11.45, Z 29.39) | +850 | 馬達外徑約 11、機身 X 10.15–12.85；裝在右凸輪軸支架與上蓋上（EP31 p.14），與主凸輪軸幾乎同心 |
| 驅動輪（256 齒＋平皮帶面 Ø14.5） | `DRIVE_AXIS` (10.40, 20.80) | −69.73 | 齒圈 X 13.06–14.00；空套在驅動軸上。2026-12-23 由 Y 11.95 往前移，見 `research/notes/12` 第 5 節 |
| 驅動軸、離合器臂、12 齒小齒輪 | 同上 | −11×cam 角 | 掛 `cam`；離合器在驅動輪內側（右端） |
| 主凸輪軸、132 齒大齒輪 | `CAM_AXIS` (11.0, 29.8) | +cam | |
| 平皮帶 | 中心面 X 14.75、寬 1.2、厚 .18 | — | 穿過後橫梁窗 X 11.4–17.6 |
| 中間軸 | `INTER_AXIS` (−9.07, 37.16)，X 13.25–35.625 | −240 | 左端驅動輪直徑 `INTER_PULLEY_D` 4.08；右端由 #12、左端由立柱右壁的托架承住 |
| 分類器皮帶（**交叉**，EP31 Fig. 11） | 面 X 34.87（`BELT_DIST_X`） | — | 1：1；`DIST_PULLEY_D`；中間軸上的皮帶輪是雙槽，外側那條溝 X 35.34（`BELT_PI_X`）帶動 pi stacker |
| 分類器離合器軸 | `DIST_KNOB` (5.10, 71.43) | +240 | 齒輪同時咬前上、前下螺桿，1：1 |
| 前上、前下螺桿（右牙） | Y 6.01；Z 71.99、70.87 | −240 | 把字模往 +X 送 |
| 後螺桿（左牙） | Y 7.59；Z 71.99 | +240 | 與前上螺桿齒輪 1：1（中心距 1.58） |
| 鍵盤皮帶 | 面 X 31.20 | — | 節圓 3.50 → 3.00 |
| 後滾筒軸／前滾筒軸 | `KB_ROLL_REAR`／`KB_ROLL_FRONT` | −280／+280 | 右端等大齒輪嚙合，X 29.0–29.9 |
| 組字器皮帶輪軸 | Y 軸，`ASM_SHAFT` (X 28.00, Z 37.16)；軸承在 #12 的凸台 Y −14.20…−10.95 | −448 | 螺旋傘齒輪 28：15，主動輪在該軸 +X 側、從動輪在中間軸前方 |
| 圓皮帶 | 面 Y −14.80 | — | 節圓 3.75 → 3.00；在鍵桿前方、面板架後方 |
| 組字皮帶輪軸 | Y 軸，`BELT_LO` (14.05, 36.32) | −560 | 正面看逆時針；由前到後：齒輪、固定輪、空轉輪（空轉輪在最後面，以墊圈 D-1857 鎖在軸端） |
| 星輪軸 | Y 軸，(11.02, 34.60) | −344.6（`STAR_RPM`） | 角度＝−2067.7·drive（零位見第 3 節）；六個齒輪 `AS_GEARS` 32→52‖26→26→26→26、徑節 24，軸心 `AS_AXES`（`research/notes/14` 第 3 節） |

皮帶本體（DR_InterBelt、KB_DriveBelt、AS_DriveBelt、DI_Belt、AS_Belt）做成封閉帶狀網格，直線段與輪相切、包在輪上；表面流動在第 8 階段用材質表示，位置不動。

## 7. 機構之間的接點

「凸輪表」指 `kin.CAMS`：滾子中心 `roll(t)`、半徑、型式。輪廓一律用 `kin.radial_profile`／`axial_profile` 產生（取 720 點以上），兩邊就會吻合。

| # | 內容 | 甲方（提供面、凸輪、孔） | 乙方（從動件；負責宣告接觸） |
|---|---|---|---|
| 1 | 凸輪 1 × 第一升降輔助桿滾子 | A DR_Cam01 | D DL_FECamRoll，滾子 `kin.FE.roll` |
| 2 | 凸輪 2 × 推桿 rider | A DR_Cam02 | E DI_ShifterRider，`kin.SH.nose`（圓頭 r .45，Y 11.0） |
| 3 | 凸輪 3 模盤轉動齒段、鎖定 shoe × 傘齒輪、方塊 | **B 全包**：DR_SegmentShort／Long、DR_SquareShoe、CA_Bevel*；A 的 DR_Cam03 只提供環板（X −12.25…−11.82，半徑 7.0–8.9，前後無凸出物）讓 B 鎖上 | B |
| 4 | 凸輪 4、5 × 夾口閉合、齊行滾子 | A | C，`kin.JU.roll("vc"／"ju")` |
| 5 | 凸輪 6 × 第二升降凸輪桿滾子 | A | D，`kin.SE.roll` |
| 6 | 凸輪 7、8 × 泵、鍋滾子 | A | B，`kin.PUMP.roll`、`kin.POT.roll` |
| 6b | DR_PotReturnCam（小鉤片，C52 p.98、140 的 C-1562）× CA_PotReturnShoe（B-64，帶圓柱凸起的小板，鎖在鍋桿右側）：只在鍋沒有自己退回時才拉它，正常循環保持間隙 | **B 全包兩件**；A 的大齒輪左面 X −3.35 留平面，X −3.50…−3.35 淨空 | B |
| 7 | 凸輪 9 右面的溝槽（DR_MoldShoeLarge／Small）× CA_MoldCamRoll | A（槽寬 1.504+.012，半徑 `radial_profile`，X −1.75…−.90） | B，`kin.MS.roll` |
| 8 | 凸輪 10 外帶、內帶端面 × 傳送滾子、移轉滾子 | A（`axial_profile`，k＝10、11；半徑差見 `kin.DL.ROLL_Y`、`kin.TR.ROLL_Y`；內帶端面 X 5.10–6.37） | D，滾子軸沿 Y；滾子中心 `kin.DL.roll_at`、`kin.TR.roll` |
| 8b | 傳送滾子 DL_CamRoll（LMP 編號 27）× 停機掣子 DR_StopPawl：滑座走到左端前 .080，滾子左緣把掣子往 −X 推離停止桿，機器自動起動 | A：掣子受推面在滾子高度處的 X ＝ `kin.ST.face(滑座離右端的距離)`；kbd 段照它擺開，cam 10–13° 滑過停止桿後彈回 | D：滾子與叉頭在 Y 3.05 以後，前方（Y ≤ 2.97）讓給停止桿尾端；接觸由 A 宣告 |
| 8c | 移轉滾子 RE_TransferCamRoll（41）× 安全掣子緩衝柱塞 DR_SafetyBuffer（48，C-1270）：270–272° 滾子到內帶凹底時壓下柱塞，經螺絲 49 把安全掣子推離停止桿 | A：柱塞裝在凸輪 10 內帶凹面的孔裡，圓頭高出凸輪面；方位與高度由 `kin.TR.roll(270)` 算 | D 只提供滾子；接觸由 A 宣告 |
| 9 | DR_EjectorCam（徑向面，方位 `kin.EJ.lug()`、尖端半徑 `tip()`）× TR_EjectorPawl 圓頭；DR_EjectorLug（`lug_back()`、`tip_back()`）× TR_EjectorShoe | A，X 道 LANE_EJ／LANE_SHOE | C |
| 10 | 停機、安全掣子（凸輪 10）× 上停止桿 26 → 下停止桿 27 → 叉桿 35 → 離合器凸緣；LMP Fig. 2-21…7-21，定案見 `research/notes/12`、常數 `kin.ST` | A 全包：掣子是徑向平躺的長方塊，鉸銷在凸輪轂端、軸線沿切線方向，被推時往 −X 擺；只有**一支**直立軸 BB-199（下端座在底座、上端在立柱後壁托架 31），開槽裝兩支停止桿，外套直立起動桿 BB-392 | — |
| 11 | DR_SafetyPawlCam（在凸輪 10 上）× RE_SESafetyPawl，動作 `kin.T("safety_pawl_se")` | **D 全包兩件**（支座用 A.fuse 加在立柱或右支架上）；A 的凸輪 10 右面留平面 | D |
| 12 | 人工起停：手柄 46（E-147）裝在立柱前面的托架 50（E-1112），肘節連桿 48 → 連接桿 66（DR_StartRod，E-152，扁桿，走立柱左外側）→ 叉桿端柱 45。示範流程中手柄停在中間位置不動 | A 全包。叉桿直立銷 `ST.FORK_PIN` 座在 FR_CamBracketR 前腳；轉角 `ST.fork(r)`、端柱 `ST.stud(r)`（r＝脫開量）；柱高出 E-406 頂面（Z 22.92）並有大頭 | 見 12b |
| 12b | 安全停機連接桿 JU_VABar（E-406）× 端柱 45：兩支連接桿的後叉都套在端柱上，E-406 疊在 E-152 上面；叉口前緣在端柱接合位置前方約 .03，所以停機掣子讓端柱後退時桿子不動 | A：端柱半徑常數 `R_STUD`；另提供 `release(dy)`→端柱由接合位置往後 dy 時，叉桿、凸緣、離合器桿、摩擦靴的覆寫值 | C：桿在 X `ST.ROD_X`、Z `ST.VABAR_Z`，前端被搖桿 JU_VALever（E-201，孔位比 `ST.VA_RATIO`）往後推，**只接觸、不銷接**（夾口架要能翻下）；`safety("vise_open")` 用 A 的 `release` 接到離合器。不經過手柄 |
| 13 | 夾口架上的定位座 CA_StudBlock*、抵擋塊 CA_BankingBlock* | C 的 JU_ViseFrame | B 用 A.pad／A.fuse／A.screw 自己加座 |
| 14 | 鍋腳 × JU_ViseShaft（直徑 1.25，`P.VISE_SHAFT`） | C | B |
| 15 | 鍋、泵的支軸：CA_PotLeverShaft（`kin.POT.LEV_PIVOT`，裝在**鍋身**上，隨鍋擺動）；泵托架上軸 `kin.MS.PIVOT` (5.60, 41.00)、下軸 `kin.PUMP.PIVOT` (6.66, 37.96) 由立柱後上方伸出的托架支撐 | B 全包（托架用 A.fuse 加在 FR_Column，或加 BOM 零件） | — |
| 16 | 泵安全停止桿 JU_PumpStop* × CA_PumpLever：齊行未完成時擋住泵桿下降 | C 全包（要在泵桿上加凸耳就用 A.fuse("CA_PumpLever", …)） | B 只需留出泵桿右側 X −3.9…−3.4 的空間 |
| 17 | 模滑座上的背刀 TR_KnifeBack、擦拭片、JU_VADog | B 的 CA_MoldSlide（在模盤背面 Y −14.9 附近、X .3–2.2 留安裝面） | C 用 A.pad 加座 |
| 18 | 第一升降滑座上的 JU_VAScrew、TR_SlugCam | D 的 DL_FESlide | C 用 A.pad／A.screw 加 |
| 19 | 第一升降滑座的導條（DL_FEGib*）× 夾口架 | C 的 JU_ViseFrame 前面 Y −20.65 | D 用 A.pad／A.screw 加 |
| 20 | 第一升降軸 DL_FELeverShaft（`P.FE_SHAFT`，直徑 1.25，X `FE_SHAFT_X`） | D | C 的 TR_EjectorLever 套在上面（X 道 LANE_EJ） |
| 21 | 齊行軸 JU_LeverShaft（`P.JUST_SHAFT`、X `JUST_SHAFT_X`）；第二升降軸 RE_SEShaft（`P.SE_PIVOT`、X `SE_SHAFT_X`） | 機架支架的軸承孔（m11 已開） | C／D |
| 22 | 間隔楔下端 × 齊行橫桿頂面 `path.jbar_z(c, x)`；夾口開度 `path.jaw_open(c)` | C（JU_Bar、JU_Jaw*） | 字模與間隔楔（lines.py）已定 |
| 23 | 字模行 × 各滑座、手指 | `path.py`：字模的高度 `elev_z`；升降架本體 `elev_slide`（含落回）；組字滑座手指 `asm_slide`；傳送短指 `del_x`；取樣點 `kbd_marks()`；`cam_pose`、`pusher` | D、E、G：手指、軌面照這些函數放，與字模間隙 .002–.010 |
| 24 | 傳送通道、組字升降架、移轉通道、第一升降夾板相接的端面 | 分界 X：升降架 5.20｜傳送通道；傳送通道左端與夾板右端 −1.80；移轉通道 −1.75…7.5；間隔楔盒 7.66 起 | 各自留 .03–.06 間隙，端口倒角 |
| 25 | 升降架與傳送滑座的連鎖（LMP Fig. 3-9、4-9；C51 p.248、254）：升降架到頂，AS_ReleasePin 頂開 DL_Pawl，滑座放出；同時 AS_ElevLatch 勾住 AS_ElevStopBar；滑座帶著 DL_ReleasingBar 左移，整行離開後才推開鎖扣，升降架落下 | G：AS_ElevBack 背面在 Y −16.25 之前，左端 X 5.2–6.2 背面與右端 X 10.65–11.1（Y −16.54…−16.24、Z 36–41.4）留空給 D 加凸座與零件 | **D 全包五件**（DL_Pawl、DL_ReleasingBar、AS_ReleasePin、AS_ElevLatch、AS_ElevStopBar）；AS_ElevBack 還沒出現時先用 `path.elev_slide` 自己驅動。鎖扣在 `path.elev_free()` 被推開。銷頂開掣子後，滑座左移時不可撞到仍在上面的銷 |
| 25b | 升降架手柄組（C51 p.250–251）：軸 BB-434 沿鍵盤前緣，軸心 (Y −26.35, Z 24.55)、X 9.3–29.3；套管 BB-713 就是正面照鍵盤前緣的亮圓桿；左端槓桿走 X 9.15–9.65 的窄道往後上方到升降架下方，經連桿推升降架；右端手柄朝前下方，往下壓＝升起；平衡彈簧在鍵盤右側 X 27.2–28.6 | F：KB_Body 前緣左右兩端（X 9.75–10.5、26.1–26.85，Y −25.9，Z 23.9–25.2）留實體；鍵盤零件不可進入 X < 9.7 | G 全包，軸承座用 A.fuse 加在 KB_Body 上 |
| 26 | 移轉手指 × RE_SpacebandPawl；RE_SpacebandPawl 把間隔楔送到間隔楔盒軌（X ≥ 7.66） | D | G 的 AS_SBRail*，高度照 `path.sb_slot`、`cam_pose` |
| 27 | 第二升降齒條（RE_SEBar）到達分類箱：RE_SEUpperGuide 裝在 E 的 DI_BracketL | E（在 DI_BracketL 左面 X ≈3.9–4.3 留面） | D 用 A.fuse／A.pad 加 |
| 28 | 推桿長桿：DI_ShifterShaft 在 `kin.SH.HUB` (X −16.40, Z 34.60)，Y 11–13；支座用 A.fuse 加在 FR_CamBracketL 頂部（EP31 #53 說裝在鑄模齒輪臂上，位置相近，列為偏離） | — | E |
| 29 | 鍵盤滾筒皮帶輪 KB_RollPulley ↔ DR_KeyboardPulley | A | F（皮帶由 F 做） |
| 30 | 組字器圓皮帶：DR_AssemblerPulley ↔ AS_LoosePulley／TightPulley | A | G（皮帶由 G 做） |
| 31 | 分類器皮帶：DR_DistPulley ↔ DI_ClutchPulley | A | E（皮帶由 E 做） |
| 32 | 長鍵桿上端 → 操作桿 → 擒縱桿 → 推桿 → verge | F 全包 | 鍵 n → 槽道 `P.KEY_CHANNEL[n]`；鍵 0（e）的擒縱桿輪流推 0、1 號槽 |
| 33 | 間隔楔鍵 → 立桿 KB_SpacebandRod 上端 → AS_SBKeyLever 右端（2026-12-23 改，舊版左右與動作順序都相反；依據 LMP pp.85–88、EP31 Fig. 9、`research/notes/14`） | F：鍵在鍵盤左側；鉸桿 H-2609（16 1/4 吋）把動作帶到右邊；間隔楔凸輪在**後排的最右端**，比字模凸輪大（`demo.SB_TURN` 一圈 .28 秒）。凸輪架抬起立桿，立桿下端的彈簧把它拉回。立桿上端在 X `W.SB_ROD_X` 27.15、Y ≈ −14.9、Z ≈ 42.4–42.6；升起量 `W.sb_levers(t)[2]`（最大 .148），取樣 `W.sb_marks()` | G：AS_SBKeyLever（H-874）鉸軸 `W.SB_KEY_HINGE` (20.80, 42.95)，右端掛在立桿上、左端的調整螺絲 D-875 托住 pawl 桿（接點 `W.SB_TOUCH`）；轉角 `W.sb_levers(t)[1]`。pawl 桿 D-462 繞 `W.SB_PAWL_SHAFT` (8.04, 42.69)，轉角 `[0]`，**只靠自重跟著下降**；兩個 pawl 照 `W.sb_pawl(t)` → (高度 ≤ 0, 往左移 0–`SB_SIDE`)。平時 pawl 在最高處、尖端被第一支的耳往右推開；凸輪抬起時 pawl 先落到耳下，回程才把第一支抬過擋肩放開 |
| 34 | 字模庫下端口 ↔ 組字入口上端：間隙 .035（EP31 p.28） | F（MG 下端照 `P.MAG_LO`、`path.channel_walls`） | G（入口板內壁照 `path.entrance_walls`） |
| 35 | 槽道入口隔片下端 ↔ 字模庫上端：間隙 .02–.05 | F（`P.MAG_UP`） | E |
| 36 | 傳送桿、移轉桿、間隔楔桿的軸：DL_LeverShaft (5.60, 25.60) d1.0、RE_TransferShaft (8.50, 32.40) d1.0、RE_SpacebandLeverShaft (6.10, 19.90) d.875，沿 Y（`m11_frame.P_DL`、`P_TR`、`P_SB`）；軸承套 FR_ShaftBearing 已在 m11 | m11 | D |
| 37 | 驅動軸承座 DR_DriveBearing；中間軸左座 DR_InterBracket（EP31 的 Bushing Bracket，鎖在立柱右壁），右軸承直接在 FR_DistSupport 的凸台（`BRG12`） | A | — |
| 38 | 第二升降臂末端：長桿 → 連桿 26（銷接、可擺）→ 齒條；`kin.SE.at(a)`、`SE.link(t)`、`SE.bar(t)`，取樣用 `path.SE_KNOTS`。齒條保持直立，由中間通道**直上直下**離開；到頂由上導座推連桿背面坐進分類箱端，停止掣子在齒條坐定時頂起 | D 全包 | E：分類箱端、推桿滑座讓出齒條的路徑（`SE.bar`） |

- 別人負責的件還沒出現時，照本表的座標先做；出現後再一起檢查。兩個機構互撞時，**表中乙方先讓**；若乙方確實無法讓，寫進回報。
- 不要替別的模組畫零件（表中指明「全包」者除外）。「全包」的 DR_* 由 B、D 在自己的模組裡建立；`bom/10_Drive.csv` 的那幾列要改時寫在回報裡，由主控統一修改（A 看到這幾件列在 TODO 是正常的）。

### 模組要提供的測試函式（驗收程式會呼叫；沒有對應功能的不用做）

- `m01_keyboard.press(n, u)` → `{物件: {通道: 值}}`：鍵 n 按下後 u 秒時，整條動作鏈（鍵、立桿、trigger、yoke、凸輪、短長鍵桿、操作桿、擒縱桿、推桿、verge、前後 pawl）的覆寫值，格式同 `A.fk(state, over=…)`。90 個鍵都要能用，示範的 12 鍵也用同一組函數產生曲線。間隔楔鍵用 n＝"space"。
- `safety(name)` → `{"over": {物件: {通道: 值}}, …}`：A `clutch_stop`（停機 pawl 推開離合器）、C `vise_open`（滑座沒坐到底→桿被模盤 dog 推動）與 `pump_stop`（行太鬆→泵桿被擋）、D `second_elevator`（安全 pawl 擋住第二升降臂）、E `distributor_stop`（螺桿受阻→離合器退開）。回傳觸發狀態的覆寫值與可量測的接觸零件對名稱，說明寫在函式註解。

## 8. 拆解方向

總順序固定：外殼與固定件 → 字模庫 → 分類機構 → 組字機構 → 升降與傳送 → 鑄造機構 → 主凸輪軸 → 機架。拆到某一組時，前面各組已經不在。
先後與方向由 `linotype/explode.py` 依零件的**真實形狀**推出（射線判斷沿哪個方向抽得出來），不必逐件寫 `A.out`。模組要做的是讓每一件真的拆得開：
自己跑 `tools/unbuild.py -- --own NN`，列為「卡死」的零件＝在真機上也裝不進去（少了接縫、孔太小、軸肩在錯的一側），要改設計。
只有真的需要轉彎才拿得出來的零件（例如箱形鑄件裡的螺栓），用 `A.route(item, [(dx,dy,dz), …])` 給分段路徑（世界座標、吋；最後一段只看方向）。

## 9. 分工與資料

共同必讀：本文件、`spec.md`、`research/notes/07`–`09`、自己那幾個 `bom/*.csv`、`linotype/kin.py` 與 `path.py` 中相關的類別與函式。LMP＝*Linotype Machine Principles*，頁圖在 `research/raw/pages/LMP-chapterN_pMMM.jpg`；C51／C52 為零件目錄，全部頁面已轉成圖：`research/raw/pages/c51a/…_pNNN.jpg`（第一冊，NNN＝印刷頁 +10）、`c51b/…_pNNN.jpg`（第二冊，NNN＝印刷頁 −233）、`c52/…_pNNN.jpg`（NNN＝印刷頁 +18），左頁是零件照片、右頁是名稱與機型欄；EP31 為 Model 31 安裝手冊，圖在 `research/refimg/ep31/fig_p*.jpg`。

| 代號 | 模組檔 | 內容 | 主要圖頁 |
|---|---|---|---|
| A | `m10_drive.py`（10） | 凸輪軸與十個凸輪、驅動軸、離合器、停機連桿、馬達、中間軸、皮帶輪 | LMP ch21、22；C52 p.126–147（已轉圖 `pages/c52/`）；notes 05 A–C、09；EP31 Fig. 1、6、11、13 |
| B | `m06_casting.py`（06，外加 DR_Segment*、DR_SquareShoe、DR_PotReturnCam） | 模盤與四個鑄模、模滑座、模盤轉動齒輪、熔鉛鍋、泵、鍋腳與鎖緊桿 | LMP ch12、13；C52 p.24–65；notes 04 C–D、08 §1–2、09 §7；EP31 Fig. 2、3 |
| C | `m05_justify.py`（05）、`m07_eject.py`（07） | 夾口架、夾口、齊行、安全停機、推出、修刀、鉛條與收集盤 | LMP ch10、11、14、15、16；C52 p.8–23、76–109；notes 04 B、E、F；EP31 Fig. 2、5 |
| D | `m04_delivery.py`（04，外加 AS_ReleasePin、AS_ElevLatch、AS_ElevStopBar）、`m08_recovery.py`（08，外加 DR_SafetyPawlCam） | 傳送滑座與通道、第一升降臂、移轉滑座、間隔楔桿、第二升降臂 | LMP ch9、10、17；C51 p.242–281；C52 p.1–8；notes 03 F、05 D–E；EP31 Fig. 2、5、10 |
| E | `m09_distributor.py`（09） | 分類箱、抬升、七層分類軌、三螺桿、離合器、推桿、槽道入口 | LMP ch18、19、20；C51 p.282–339；notes 05 F–G；EP31 Fig. 6、11 |
| F | `m02_magazine.py`（02）、`m01_keyboard.py`（01） | 四個字模庫、庫框與升降、擒縱整條鏈、鍵盤 | LMP ch3、4、27；C51 p.2–53、72–133；notes 02；EP31 Fig. 6–10 |
| G | `m03_assembling.py`（03） | 組字入口與導片、輸送帶、星輪、組字滑座、組字升降架、間隔楔盒 | LMP ch5–8；C51 p.196–261；notes 03 A–E；EP31 Fig. 5、9；LINE49 正面照 |

LN（`lines.py`，1,820 個字模與 12 支間隔楔的全程動作）、機架 m11、檢查程式、整合由主控負責。字模與間隔楔的路徑已驗證彼此不互穿，**不要改**；機構要讓路給它們。

## 10. 完成標準：分兩次交件

### 第一次交件：機構骨架會動、不互穿

1. 所有軸、支點、滾子、桿、連桿、滑座、齒輪、凸輪、彈簧、夾具、軌道都在介面座標上，動作由 `kin`／`path`／`demo` 算出並宣告（turn、joint、gear、cam、spring、touch）。功能動作真的由機構造成（例如夾口由楔塊壓緊、pawl 的擋面真的在字模前面），不是各自做動畫。
   外形先抓對輪廓與主要特徵（輪轂、耳座、彎折、窗口、肋），細節下一次再加；但不可用一個方塊代表一個零件。大量重複件（鍵、verge、pawl、導片、隔片）這次就要全數到位。
2. `tools/selfcheck.py --own <自己>`：沒有 FAIL。TODO（還沒做的零件）可以留到第二次交件，但要逐項列在回報裡。WAIT 可以。
3. `tools/collide.py --own <自己> --focus <自己>`：掃會影響自己的主控（cam 0:360:2、kbd 0:8.5:0.03、dist 0:12:0.07、drive 0:1:0.02），未宣告互穿 0 對。與別人的件互穿、而且照介面表是對方要讓時，寫明零件對與位置。
4. 看過至少 4 張不同角度的算圖（含運動到一半的狀態），確認沒有懸空、倒裝、比例怪異。
5. 不做照片比對、不做拆解方向、小螺絲可以先不放。

### 第二次交件（主控整合七個模組、排除衝突後再通知）：細節、照片比對、小零件、拆解

1. 清單上的零件全部到位，selfcheck 沒有 FAIL 也沒有 TODO；collide 用全部模組重跑 0 對。
2. 外形像真的鑄造、車削、銑削零件：加強肋、凸台、加工座面、圓角、倒角、螺絲槽、油孔。每個軸承有油孔或油杯；螺絲都真的鎖到東西（有過孔與螺孔）；`tools/unbuild.py` 卡死 0 件。
3. 與參考圖並排比較至少 3 輪，每輪列出 ≥ 10 個差異並修正主要差異。紀錄寫成 `verification/compare/s<階段>_r<輪>_<機構>.json`（格式見 `docs/second_delivery.md` 0.5），主要尺寸與依據（A／B／C）、簡化之處、已知問題寫在 `docs/modules/<nn>.md`。

## 11. 回報格式（最後一則訊息，700 字以內）

1. 完成的零件種數／清單種數、尚缺的件與原因。2. selfcheck、collide 的實際輸出摘要（含指令）。3. 與介面表不同的地方。4. 需要主控處理的事（中央檔案的修改建議、和別人衝突的零件對）。5. 「timing.csv 變數 → 用哪個物件的哪個方向可以量到」對照表。6. 最不確定的 3 點。沒做完就照實說做到哪裡。
