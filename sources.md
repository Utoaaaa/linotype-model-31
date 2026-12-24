# 資料來源

查閱日期：2026-12-22。原始掃描檔不進版本庫，網址、大小與 sha256 在 `research/manifest.json`，逐份摘記在 `research/notes/`，查不到的項目在 `research/search_log.md`。

## 一、可信度分級規則

`parts.csv` 與 `timing.csv` 的「可信度」只用 A、B、C，並以該列**最弱的依據**為準：

| 等級 | 條件 |
|---|---|
| A | 該零件的存在、名稱與建模用的主要尺寸，都出自點名 Model 31（或 All Models）的資料。LMP 第 18 章註明適用所有單分類器機型，視同 A |
| B | 零件的存在有 Model 31 資料，但形狀或尺寸由通用手冊、其他機型、圖版比例或照片量得 |
| C | 找過但沒有資料，由機構關係或配合需要推定；每列都附 `search_log.md` 編號 |

- 原廠料號只填在頁面影像上核對過的（清單在 `research/pn_verified.csv`）。
- 圖版沒有比例尺，從圖版量得的尺寸一律最高 B。

## 二、來源清單

| 編號 | 資料 | 連結 | 適用機型 | 用到的頁碼或圖號 |
|---|---|---|---|---|
| EP31 | *Erection Procedure for the Model 31 Blue Streak Linotype* | https://archive.org/details/ErectionProcedureForTheModel31BlueStreakLinotype | Model 31 | PDF p.3 平面圖；Figs. 1、3、4、6–13；步驟 #1–160；p.28 間隙 |
| EP32 | *Erection Procedure for the Model 32 Blue Streak Linotype* | https://archive.org/details/ErectionProcedureForTheModel32BlueStreakLinotype | Model 32（與 31 共通部分） | 與 EP31 對照的差異段落 |
| LINE49 | *The Linotype Line*, 1949 | https://archive.org/details/MLCTheLinotypeLine1949 | 各機型；p.4 為 Model 31 | p.4 正面全機照與規格 |
| C51-1 | *Linotype Parts Catalog No. 51, Part 1*（1952） | https://archive.org/details/LinotypePartsCatalogNo51AssemblingDistributingPt1 | Models 5、29–32，逐列標機型 | pp.2–19、50–53、72–87、92–103、118–133、202–237 |
| C51-2 | *Linotype Parts Catalog No. 51, Part 2*（1952） | https://archive.org/details/LinotypePartsCatalogNo51AssemblingDistributingPt2 | Models 5、29–32，逐列標機型 | pp.240–287、304–339、409–411、415 |
| C52 | *Linotype Parts Catalog No. 52, Casting and Driving Mechanisms* | https://archive.org/details/LinotypePartsCatalogNo52CastingAndDrivingMechanisms | Models 5、29–36，逐列標機型 | pp.1–8、10–24、26–35、42–55、60–65、76–109、128–147、150–153、162–163 |
| LMP | *Linotype Machine Principles*（Mergenthaler Linotype Co., 1940） | https://linotype.org/OnLineDocs/LinotypeMachinePrinciples-1940/LMP-TOC.html | 通用；p.5 說明多數插圖以 Model 31 為準，第 18 章適用所有單分類器機型 | 第 1–23、27、31 章；Figs. 1-5、1-6、1-7、1-8、2-13、4-10、4-17、6-17、6-18、9-17、10-17、11-17、1-21、1-22 |
| GM2 | *Linotype General Maintenance, Part II*（1942） | https://archive.org/details/LinotypeGeneralMaintenancePartII | 通用 | 字模庫側板孔位 |
| GM3 | *Linotype General Maintenance, Part III* | https://archive.org/details/LinotypeGeneralMaintenancePartIII | 通用 | p.16–17 模盤凸輪輪廓與第二片 shoe；p.19 柱塞 |
| GM4 | *Linotype General Maintenance, Part IV* | https://archive.org/details/LinotypeGeneralMaintenancePartIV | 通用 | pp.34–35 模盤齒段；分類器間隙 |
| FP | *Linotype Finishing Procedure* | https://archive.org/details/LinotypeFinishingProcedure | 標 All Models 的條目可用於 31；標 Comet 的不採用 | FP -3-、-15-～-28- |
| WT | *Linotype Weights for Export* | https://archive.org/details/LinotypeWeightsForExport | 含 Model 31 | pp.31–59 拆機順序；淨重 |
| LUB | *Linotype Lubrication* | https://archive.org/details/LinotypeLubrication | 通用 | 油孔位置 |
| MT | *Linotype Micro-Therm Electric Pot Manual* | https://archive.org/details/LinotypeMicroThermElectricPotManual | Comet 型電鍋，只供配置參考 | 控制盒、加熱器配置 |
| CMM | *Care and Maintenance of Matrices*（610.23） | https://archive.org/details/LinotypeCareMaintenanceMatrices_610_23_B_U_25X | 通用 | p.7 擒縱剖面 |
| UMI66 | *Useful Matrix Information*（1966） | https://archive.org/details/MLCUsefulMatrixInformation_610_11_4_5_66_20X | 通用，含 90 槽 | pp.4–19、57–66、73–74、105–112、122 |
| UMI34 | *Useful Matrix Information*（1934） | https://archive.org/details/MLCUsefulMatrixInformation_610_11_08_34try2 | 通用 | p.10 齒形表 |
| C56 | *Linotype Accessories and Supplies Catalog 56* | https://archive.org/details/linotype-accessories-and-supplies-catalog-56 | 通用 | p.19 字模庫容量；pp.23–24 間隔楔；pp.31–34 轉速與馬達小齒輪 |
| HL | Harding & Loomis, *Linecasting Operator-Machinist*（1958） | https://archive.org/details/HardingLoomisLinecastingOperatorMachinist1958 | 通用，作者實測，非原廠規格 | pp.5、7、17、67、76、87–100、124–140、145–160 |
| TTS | *Linotype Handbook for Teletypesetter Operation*（1951） | https://archive.org/details/LinotypeHandbookForTeletypesetterOperation1951 | 通用 | pp.15、42–43 轉速 |
| INT | *Intertype: Its Function, Care, Operation and Maintenance*（1929） | https://archive.org/details/intertypeitsfunc00sincrich | Intertype，**不是 Linotype** | Figs. 117、167–175（凸輪角度、側視配置） |
| LG | Legros & Grant, *Typographical Printing-Surfaces*（1916） | https://archive.org/details/typographicalprintingsurfacestechandmechoftheirproductionlucienlegrosjohngrant1916crop | 早期 Linotype | pp.427–429 動作先後 |
| SW | Swank & Means, *Linotype Mechanism* | https://archive.org/details/linotypemechanis00swan | 早期 Models 1–19 | 凸輪順序、螺桿牙數 |
| GUT1 | *Linotype Manual* | https://www.gutenberg.org/ebooks/49667 | 早期機型 | pp.12、57 |
| GUT2 | *Linotype Mechanism* | https://www.gutenberg.org/ebooks/69975 | 早期機型 | pp.29–30 |
| SV47 | *Grundregler för betjäning och vård av sättmaskinen Linotype*（1947） | https://archive.org/details/grundregler-for-betjaning-och-vard-av-sattmaskinen-linotype-1947 | 通用 | Plansch 19b |
| FILM | *Typesetting: Linotype*, Parts I–II（1960） | https://archive.org/details/Typesett1960 、 https://archive.org/details/Typesett1960_2 | Linotype 與 Intertype 混用 | Part I 440–550 s、792–880 s；Part II 0–154 s、176–330 s、374–420 s、770 s 起 |
| CM-A | Wikimedia Commons：1945 Linotype Model 31, Tallahassee | https://commons.wikimedia.org/wiki/File:1945_Linotype_Model_31,_Tallahassee_Automobile_Museum.jpg | Model 31 | 右前方全機照 |
| CM-B | Wikimedia Commons：Linotype machine at the Washington Post（DSC05521、05524、05526、05530、05534） | https://commons.wikimedia.org/wiki/File:Linotype_machine_at_the_Washington_Post_-_DSC05521.JPG | Model 31（檔名與展示牌） | 正面、左前、右前、鍵盤、特寫 |
| CM-C | Wikimedia Commons：Linotype matrices、distributor、mold disk、mold and pot、justification、Escapement | https://commons.wikimedia.org/wiki/File:Linotype_matrices.png | 通用 | 字模行、間隔楔、分類器、模盤、鍋剖面 |
| PAT | US436532、US734746、US816841、US838064、US1107399、US2112177、US2683525、US2846055 | https://patents.google.com/patent/US436532A/en | 各時期 | 只搜尋說明書文字，附圖沒有看；沒有用到數值 |

影像本身的著作權屬原作者或原出版者，本專案只在本機比對，不附在版本庫裡。

**原掃描影像**：EP31、EP5、EP32（Model 32 安裝手冊）、LINE49、C51-1、C51-2、C52 另外下載了 archive.org 同一筆資料裡的 `*_jp2.zip`（掃描原檔）。
`_text.pdf` 裡的影像經過重度壓縮，圖中的小零件糊成一片；原掃描的 Fig. 1–13 每張約 2007×2599 px，螺絲槽、皮帶與編號都看得清楚。
量測與並排比對一律用原掃描：`zsh tools/scan.sh <代號> <PDF 頁>` 轉出單頁，相機由 `tools/photo_hi.py` 解算（鍵名 h1…h49）。網址與雜湊值在 `research/manifest.json`。
C51-1 的 PDF 頁＝印刷頁＋10；C51-2 的 PDF 頁＝印刷頁－233；C52 前半＋12、後半＋18。

**博物館照片**：除 CM-A、CM-B 外，Commons 的 `MOP_linotype_8` 等近照只用來辨認零件外形，不量尺寸。

## 三、版面座標的求法

座標：X 向操作者右方、Y 向後、Z 向上，原點在底座圓筒中心的地面，單位 mm（計算用吋）。

1. EP31 平面圖給出四個腳座、機深 62"、機高 79"（A）。
2. `tools/photocal.py` 用腳座與機高校正 LINE49 正面照的相機；`tools/photobundle.py` 再把 EP31 Fig. 6 右側照與正面照聯合求解，最大殘差 2.69σ。
3. 由此量出凸輪軸、驅動軸、第二升降臂支點、第一升降臂軸、分類器手輪、鍵盤滾筒等位置，精度約 ±0.7–1"（B）。
4. 照片看不到的內部位置，用手冊印出的行程、間距與齒數推算，並標 B 或 C。

## 四、資料衝突與取捨

| # | 項目 | 說法 | 採用 | 理由 |
|---|---|---|---|---|
| 1 | 整機全寬 | EP31 文字印 81"；同頁圖面與 LINE49 照片量得約 61"；Model 5 同一張圖印 61" | 61" | 81 與圖面、照片都不合，應為誤印 |
| 2 | 星輪外徑 | C51-1 p.232–233：Model 31 用 1" 或 1 3/8"；FP -21-：全部用 1 3/16"（D-5912） | 1" | D-5912 不在 1952 年目錄索引，應是後來的統一替換品 |
| 3 | 升降架平衡彈簧料號 | C51-2 p.251 印 H-3959，p.411 印 H-3969 | H-3959 | 零件頁為準，彈簧表疑排版錯誤 |
| 4 | 第一次齊行時推桿 | LMP p.288 說傾斜上升；LMP pp.128–130（Figs. 8-11、10-11）說兩次都水平 | 兩次都水平 | 第 11 章有專圖與機構理由（夾口桿同時頂左推桿） |
| 5 | 整行傳送距離 | LMP p.104 說到第一升降夾口約 9"；Model 31 正面照量得行的右端要走約 12.8" | 12.87" | 9" 是通用說明，且可能只算到夾口；採 Model 31 照片（B）。模型加 .07"，讓等在右端的短指離開間隔楔的落道，仍在照片量測誤差內 |
| 6 | 夾口與鑄模間隙 | LMP p.126 約 .010"；LMP p.149 與 HL p.125 為 .003"–.005" | .004" | 後者是調整值，且兩處一致 |
| 7 | 字模庫口到前導板 | LMP p.74 為 .020"；EP31 p.28 為 .025–.045" | .035" | EP31 專屬 Model 31 |
| 8 | en／figure space 槽寬 | UMI66 印 .055"；由 pawl 尺寸推得 .060" | .060" | 與其他槽「pawl＝槽寬−.005"」的規律一致 |
| 9 | 槽 76（W）寬度 | LMP ch.20 印 .110"；UMI66 印 .100" | .100" | 與 1966 年表及 pawl 尺寸相符 |
| 10 | 23 號槽字元 | LMP 90 槽表印 p；72 槽表與鍵盤圖為 q | q | p 已在 18 號槽，屬排版錯誤 |
| 11 | 鍋容量 | LMP 約 44 lb；HL 約 38 lb | 44 lb | 原廠資料 |
| 12 | link 彈簧 B-94 線徑 | 目錄印 .261"，21 圈會超過自由長 5 3/8" | .187" | 數字不可能成立，改用可裝入的線徑（C） |
| 13 | pump 彈簧 B-319 | C52 Table 26 印外徑 1 15/16"、長 8 15/16"；Table 24 印 2 15/16"、6.638" | Table 26 | 與圖版比例相符 |
| 14 | 主凸輪轉速 | 6⅓（C56）、6½（LMP）、6⅔（貼文）轉／分 | 6⅓ | C56 有齒數可驗算：850×21÷(256×11)＝6.34 |
| 15 | 柱塞回升與鍋後退 | LG：先回升再退；linotype.org 維修頁：分離時才開始回升 | 兩者重疊 | 差異只在數度內 |
| 16 | 主凸輪動作角度 | 沒有任何原廠角度表；INT 圖面量得的角度屬 Intertype | 依 INT 與 GM3 量測，並以齒段 7：21 齒校正 | 全部列為 B 或 C，見 `timing.csv` |
| 17 | 間隔楔的耳 | HL 只給耳高 .091"；LMP Fig. 6-17 明說比字模耳寬 | 耳寬 .90" | 由 CM-C 照片比例量得（B）；這個差異是移轉時分離兩者的關鍵 |
| 18 | spec 寫「90 槽道」 | LMP p.58、p.271：槽道編號 0–90，共 91 槽，鍵有 90 個 | 91 槽、90 鍵 | 以原廠資料為準，e 字佔兩槽 |
| 19 | 組字升降架行程 | LMP p.93「about five inches」；L49 與 EP31 Fig. 5 兩張 Model 31 照片量得 4.3–4.5" | 4.27" | 兩張本機照片一致，且與夾口蓋、傳送通道、移轉通道的高度鏈閉合，見 `research/notes/07_layout_levels.md`（B） |
| 20 | 主凸輪軸位置 | LMP Fig. 1-13 比例圖為 Y 12.4、Z 28.2；132／12 齒、8 DP 與驅動軸照片位置得 Y 11.0、Z 29.8 | 後者 | 齒輪中心距可驗算，剖面圖的位置只能當參考（B） |
| 21 | 7/16" 對齊尺寸的起點 | 先前筆記以字模底起算；LMP Fig. 2-2、4-2 畫的是由下耳**上緣**起算 | 固定邊＝字模底 + .5625" | 剖面圖標註清楚（A） |
| 22 | 主凸輪軸直徑 | 先前把 C-91 的「D 1.995–2.020」當成內徑；C52 p.142 的圖顯示 D 是擋圈長度 | 直徑 3 1/4" | C52 p.136 以大齒輪外徑校正量得 3.2"；LMP Fig. 1-13 為 3.3"（B） |
| 23 | 右支架的 X 位置 | EP31 Fig. 1 照片量得支架中心 X ≈9.8；第二升降臂軸 B-223 長 23 1/8"（A）裝不下那個間距 | 支架中心 X 8.2；第二升降軸的軸轂偏左，X 5.20–7.72 | 2026-12-24 解開：支點高度改正（第 26 項）後重解 Fig. 1 的相機，後腿、齊行軸轂、上蓋的 X 都落在模型 ±.45 內，只有第二升降軸轂偏左，右端正好是 23 1/8 吋軸的末端（B）。同日再更正底座彈簧座的定位點後重解：兩支架仍相符（±.9；以支架兩端定位時 ±.3），但傘齒輪、移位桿拉簧等前側零件比模型偏右約 1 吋，原因未明，列為殘差 |
| 24 | 驅動軸的前後位置 | 早期用 EP31 Fig. 6 單張近似校正得 Y 12.0；五張照片聯合求解相機後，同一張圖得 Y 10.0–10.6 | Y 10.40 | 停機叉桿 BB-13 的臂長比與彎曲方向（C52 p.126）也只在這個位置吻合，見 `research/notes/12_start_stop.md` 第 5 節（B） |
| 25 | 上停機桿調整螺絲 E-204 的長度 | C52 p.23 印 3/8"-16 × 7/16"；C52 p.127 印 3/8"-16 × 1 7/16" | 1 7/16" | p.126 照片上可數到約 25 牙、長徑比約 5，長度約 1.5–1.7"，不可能是 7/16"；p.23 應是漏印「1」（A） |
| 26 | 第二升降臂支點的高度 | EP31 Fig. 6 早期讀值 Z 32.85；後來由單張相機重解得 34.46 | (Y 21.45, Z 32.80) | 重解用的相機沒有自己的定位點。以同一張圖的齒圈 Ø16.125 為尺，支點比驅動軸高 11.9±.3；實機左側照也比凸輪軸高 3.1–3.2，見 `research/notes/07_layout_levels.md` §E（B） |

## 五、推得的齒數

| 齒輪 | 齒數 | 依據 | 等級 |
|---|---|---|---|
| 主凸輪大齒輪／小齒輪 | 132／12 | LMP p.287 印 132；減速比 11：1（LMP ch.21、C56 p.31） | A／B |
| 馬達小齒輪／驅動輪 | 21／256 | C56 p.33、C52 p.129 | B |
| 模盤／模盤小齒輪 | 124／31 | LMP Fig. 1-12 齒距概算 122–126，且必須為 4 的倍數（小齒輪一圈＝盤四分之一圈） | B |
| 模盤轉動傘齒輪 | 14 | EP31 Fig. 1 照片可直接數；HL p.140：方塊兩種側邊各為四齒與三齒，2×(4+3)＝14 | A |
| 模盤轉動正齒輪（短軸／長軸） | 44／22 | LMP Fig. 5-12 數齒；徑節 10 由圖上比例推得 | B |
| 模盤轉動齒段 | 7 與 21 | C52 p.142 圖版可數；兩者 1：3 與 ¼：¾ 圈一致；換算每齒 3.43°，長段 72°，與 GM3 量得的 71° 停留相符 | B |
| 分類器與鍵盤齒輪 | 見 `parts.csv` | 沒有印出值 | C |
