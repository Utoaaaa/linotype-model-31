# 搜尋紀錄

`parts.csv`、`timing.csv` 中標為 C 級的項目，必須在「搜尋紀錄」欄填入這裡的編號，表示「找過、沒找到」。
日期皆為 2026-12-22。來源簡稱見 `sources.md`；頁碼為印刷頁。

## 一、找資料的過程

| 編號 | 位置 | 查詢內容 | 結果 | 結論 |
|---|---|---|---|---|
| S001 | archive.org advancedsearch | `linotype parts`（50 筆，查可取得性） | 找到 Catalog No. 51 Pt1／Pt2、No. 52 | 下載三份 |
| S002 | archive.org advancedsearch | `linotype`（200 筆） | 手冊、期刊、影片混雜 | 用來挑選識別碼 |
| S003 | archive.org advancedsearch | `linotype AND (parts OR catalog OR manual OR instruction OR model) AND mediatype:texts`（150 筆） | Erection Procedure Model 31／32、Weights for Export、General Maintenance I–IV、Lubrication、Finishing Procedure 等 | 下載約 20 份 |
| S004 | archive.org advancedsearch | `mergenthaler AND (line OR blue streak OR model) AND mediatype:texts` | The Linotype Line 1949、Model 33 catalogs | 下載前者 |
| S005 | archive.org metadata | 約 24 個識別碼逐一查檔案清單 | 都有 `_text.pdf` 與 `_djvu.txt` | 可搜尋文字層 |
| S006 | linotype.org | Linotype Machine Principles 目錄與 /OnLineDocs/ | 36 章＋索引皆有 PDF | 全部下載 |
| S007 | gutenberg.org | 49667、69975 | 兩書 HTML＋插圖 | 下載 |
| S008 | WebSearch（extended） | `Linotype Model 31 Blue Streak machine photograph museum` | 多個博物館頁面，多為正面照 | 列為候選 |
| S009 | WebSearch（standard） | `"Model 31" Linotype restoration photos rear view cams distributor` | 沒有 Model 31 背面全機照 | 背面改用 EP31 Figs. 1、3、7、11 |
| S010 | Wikimedia Commons API | `linotype machine`（約 190 個檔名） | 零件近照、示意圖 | 挑 20 張 |
| S011 | Wikimedia Commons API | `"Model 31" linotype`（8 個檔名） | Tallahassee 1 張、Washington Post 5 張 | 全部下載 |

## 二、找過但沒有資料的項目

| 編號 | 項目 | 找過哪裡 | 結論與替代做法 |
|---|---|---|---|
| S012 | 主凸輪軸、驅動軸、模盤中心、分類器梁、鍵盤的離地高度；底座與立柱高度、壁厚 | EP31、EP32、WT、LMP ch.23／31、FP 全文 | 沒有數字；位置由照片校正（B），壁厚推定（C） |
| S013 | Model 31 整機全寬 | EP31 印 81"；圖面與照片約 61"；Model 5 同圖印 61" | 衝突，取 61"，見 `sources.md` 四之 1 |
| S014 | 鍵距、鍵帽尺寸、鍵盤凸輪直徑、鍵桿長度 | LMP ch.3；UMI66 pp.99–112；C51-1 pp.2–19、50–53；HL（OCR） | 沒有數字；鍵距由照片與平面圖量（B），其餘依配合推定（C） |
| S015 | 字模 V 口深寬、齒寬、bar-point slot 與 font slot 尺寸 | LMP ch.2、ch.20；UMI66 全冊；CMM p.7 | 齒距 .050"、齒尖間距 1/32"、夾角 64° 有印；其餘由 LMP Fig. 6-18 比例量（B） |
| S016 | 字模庫全長、寬、厚、傾角、下緣槽距 | LMP ch.4、ch.27；C51-1 pp.78–87；HL、C56（OCR） | 沒有數字；由 EP31 Fig. 8 量（B） |
| S017 | 擒縱 pawl 行程、verge 擺角、兩 pawl 間距 | LMP ch.4；C51-1 pp.76–78；HL（OCR）；CMM | 沒有數字；由 CMM p.7 剖面與字模長度推算（B／C） |
| S018 | 組字入口斜面角度、輸送帶寬、兩輪直徑、傾角 | LMP pp.79–84；C51-1 pp.202–233；FP -15-～-24-；HL pp.58–72 | 沒有數字；上帶傾角、兩輪中心、皮帶厚由 EP31 Fig. 12 量得（39.4°，B，見 `research/notes/14_assembler_box.md`），輪徑由帶長與照片反推（C） |
| S019 | 星輪材質、轉速；組字器齒輪齒數 | LMP pp.80–83；C51-1 pp.229–233；HL pp.64–67；全部 OCR 文字檔搜尋 star 與 r.p.m.／revolution | 沒有數字；小齒輪 26 齒由 C51-1 圖版數得（B），皮帶輪齒輪 32 齒與複合齒輪大齒 52 由 p.229 背面照的軸距反推（C）。見 `research/notes/14_assembler_box.md` 第 3 節 |
| S020 | 間隔楔總長、寬、套片長、錐角 | LMP pp.85–89、234–235，Figs. 1-6、1-10、5-17、6-17、7-11、8-11；HL pp.84–95；C56 pp.23–24；INT p.3、pp.41–42；Swan pp.32–33 | 印出的數字只有厚度範圍（LMP）、耳高 .091"（HL）、總長約 4"（INT）；長楔垂長、耳底高度、寬由 CM-C 照片與上列剖面圖換算（B）；錐角與可上升量由厚度範圍與長度閉合推得（C）。詳見 `research/notes/11_frame_levers_spaceband.md` 第 1 節 |
| S021 | 組字升降架整體寬高 | LMP pp.93–97；C51-2 pp.240–249 | 沒有數字；由 LINE49 照片量（B） |
| S022 | 傳送氣缸內徑與行程、傳送秒數、返回角度 | LMP pp.98–107；C51-2 pp.254–261 | 沒有數字（C） |
| S023 | 主凸輪外徑、寬度、輪廓、滾子直徑 | LMP ch.22；C52 pp.136–143；C51-2 pp.264–273 | 只有 mold cam roll 1.502" 有印；其餘依行程與空間推定（C） |
| S024 | 第二升降臂臂長、擺角、齒條長 | LMP ch.17；C51-2 pp.272–277 | 沒有數字；由照片與兩端位置聯立（B） |
| S025 | transfer lever、spaceband lever 臂長；distributor shifter 行程 | LMP ch.17；C51-2 pp.264–267、278–281 | 沒有數字；由 5⅝" 定位與通道長度推算（C） |
| S026 | 分類軌長度與截面、螺桿外徑、螺距、軸距 | C51-2 pp.304–311；LMP ch.18、19、23 | 螺距只有「two-pitch」；其餘由 LMP Fig. 6-18 比例量（B） |
| S027 | 分類器轉速、齒輪齒數、離合器 pulley 直徑 | LMP ch.19、21；C51-2 pp.308–311、330–333；C52 pp.132–135 | 沒有數字（C） |
| S028 | matrix lift 行程 | C51-2 pp.282–287；LMP ch.18；GM4、HL（OCR） | 沒有數字；由字模耳須高過 rail 1/32"–1/16" 推算（B） |
| S029 | 字模庫上緣與 channel entrance 的相對高度 | C51-2 pp.334–339；GM4（OCR）；LMP ch.23 | 沒有數字；由照片量（B） |
| S030 | 模盤直徑、厚度、齒數；傘齒輪與正齒輪齒數 | LMP ch.12、22；GM3；C52 pp.24–35；HL ch.XIII–XV | 盤齒數由圖概算（B）；其餘依中心距配置（C） |
| S031 | mold slide 工作行程 | LMP ch.11、12；GM3；HL pp.124–140；C52 pp.26–29 | 沒有數字；須大於鎖定銷長 .350"（C） |
| S032 | 鍋擺動量、柱塞行程 | LMP ch.13；HL 鍋章；C52 pp.80–109 | 沒有數字（C） |
| S033 | ejector 總行程 | LMP ch.14；C52 pp.50–55；HL | 沒有數字；須大於鑄模厚加修刀座厚（C） |
| S034 | 第一升降、夾口、齊行、鍋、pump、推出各槓桿臂長 | LMP ch.10–14；C52 pp.4–21、50–51、98–101 | 沒有數字；由軸位（照片）與行程推算（B／C） |
| S035 | vise frame、vise cap 外形尺寸 | LMP ch.11；C52 pp.8–17 | 沒有數字；由照片與圖版比例量（B） |
| S036 | justification bar 兩次行程 | LMP ch.11、22；C52 pp.18–21；HL ch.XIII | 沒有數字；依間隔楔滑動量計算（C） |
| S037 | 馬達外形、軸徑；離合器彈簧 C-4、shifter 彈簧 B-79 尺寸 | LMP ch.21；C52 pp.144–147、162–163；C51-2 pp.410–411 | 沒有數字；外形由照片量（B），彈簧推定（C） |
| S038 | 字模庫框本體的料號與尺寸 | C51-1 pp.92–103；Pt1／Pt2 OCR | 料號查不到；尺寸由字模庫與照片推算（B） |
| S039 | 螺絲、銷、墊圈、軸承在各零件上的實際數量與位置 | C51、C52 各頁只有單件清單，沒有數量欄 | 依圖版可見位置與鎖固需要配置（C） |
| S040 | 護蓋、標牌、托盤、檯面尺寸 | LINE49；EP31 圖；C51-1 pp.2–5、208–209 | 沒有數字；由照片量（B） |
| S041 | 各零件的倒角、圓角與鑄件補強筋 | 目錄圖版與 LMP 插圖 | 只有外觀，沒有數字（C） |
| S042 | 模盤轉動齒段的齒數 | C52 pp.137、142；LMP ch.12；HL p.140 | 由圖版數得 7 與 21，與 HL 的 14 齒相符（B） |
| S043 | 起停機構：掣子、緩衝柱塞、停止桿、直立軸、叉桿、連接桿、手柄的尺寸與位置 | LMP pp.102–104、241、276–282；C52 pp.22–23、126–127、142–143；EP31 步驟 7–14、Figs. 1–2；LINE49 正面照 | 只有 1/4、1/64、1/16、1/32、15/32、15/16 等調整值；臂長由圖版比例、位置由照片與空間推定（C），見 notes/12 |
| S044 | 第二升降臂末端連桿組（G-1269、G-136、G-1821）與上導座的尺寸 | LMP pp.242–249 Fig. 11-17；C51-2 pp.274–275 | 只有銷與螺絲尺寸有印；外形由圖版比例量（C），見 notes/11 第 5 節 |
| S045 | 間隔楔釋放的時刻、pawl 的行程、尾端落在星輪上之後怎麼到行尾、星輪打滑的角度 | LMP pp.80–88 Figs. 1-5、1-6；Swan pp.34–35；HL58 pp.84–87；C51-1 pp.72–73、225–227；EP31 Fig. 9；全部 OCR 文字檔搜尋 spaceband 與 star、friction | 動作順序有文字（按鍵時 pawl 先落下、凸輪回程才抬起放開；尾端直接落在星輪上；卡住時摩擦片打滑），沒有時間與角度；時間由重力與凸輪轉速閉合（C），路徑由星輪外形與長楔斷面解出（`linotype/sbfall.py`）。見 `research/notes/14_assembler_box.md` 第 5 節 |
| S046 | EP31、EP5、EP32、LINE49、Catalog 51、52 的清晰影像（原本用的 `_text.pdf` 影像壓縮過度，Fig. 7、10、11 的小零件看不清楚） | archive.org 各筆資料的檔案清單 | 同一筆資料都附 `*_jp2.zip` 原掃描（EP31 34 頁、LINE49 16 頁、EP32 37 頁、EP5 16 頁、C51-1 243 頁、C51-2 195 頁、C52 192 頁）；下載七份，`tools/photo_hi.py` 重新解算各圖相機（Fig. 5 均方根 2.3 px，Figs. 9、11、12 與 LINE49 3.1–3.8 px）。Figs. 2、7 只能估計視角，不量尺寸 |
| S047 | 疊字器皮帶（D-4480）、驅動輪（D-1282）、星輪皮帶輪（D-1280）的尺寸與位置 | C51-2 pp.362–363；EP31 Figs. 11、12（原掃描）；LUB；EP5 步驟 45 | 料號與機型有印（D-4480 只用於 Model 31），沒有尺寸；由 Figs. 11、12 的交叉皮帶四股線與 C51-2 p.360 組立圖聯合求解：皮帶面 X 34.155、驅動輪溝底直徑 1.68（半徑 .84）、星輪皮帶輪中心 (Y −15.35, Z 41.36)（B／C，見 docs/modules/12.md） |
| S048 | 目錄只有單件圖、沒有印尺寸的小零件（護板、扣件、軟管夾、保持桿組、滑座小件）的形狀與尺寸 | C52 pp.2–3、10–11、14–15、18–21、80–83、100–103、132–135、140–141；C51-2 p.275；EP31 Figs. 2、4；GM3 p.26 | 料號與名稱有印；形狀由圖判讀、尺寸由同頁有尺寸的零件換算比例（C） |
| S049 | 字模庫護板軸與操作桿的料號（原本也列了鍵盤轉軸托架） | C51-1、C51-2 各頁零件表與 OCR 全文 | 護板軸與操作桿查不到對應的料號；位置與長度由 EP31 Figs. 6、7、9、10 量得。鍵盤轉軸的整組在 C51-1 pp.6–7 都查到了（H-4039、H-4041、H-2491、B-85…）；當初查不到料號的「轉軸托架」是看錯，Figs. 5、6 看到的是底座鑄件往前伸的兩個耳（2026-12-24 改正） |
| S050 | 傳送彈簧鉤的固定螺帽 | C51-2 pp.258–259 零件表與圖 | 圖上看得到鉤桿穿過立柱頂，零件表沒有列螺帽；尺寸推定（C） |
| S051 | 後方操作踏板的高度、斷面、支桿、與底座的接法、螺栓 | EP31 p.3 平面圖、步驟「Assemble Step to machine」、Fig. 6 右下角；EP5 步驟 40；LINE49；LMP ch.1 後視圖；HL58 全文；C56 p.78；C52 pp.152–153（Step upper A-1001 屬三角皮帶傳動，不是這一件） | 平面尺寸由平面圖（A）；踏面高約 Z 18.0（離地約 19.3 吋）、花紋節距 .42–.45、側裙約 2.1 吋由 Fig. 6 量得（B，±.6；以同一張照片裡的第一升降臂軸端就地校正）；支臂的彎曲外形、前腳、後板與頂緊螺栓也由 Fig. 6 量得（B）；前腳鎖在底座上的螺栓只知道左、右各一支（EP5），規格與位置推定（C）。2026-12-24 改判：平面圖的折斷線原先讀成圓桿，放大 Fig. 6 才看出是鑄鐵支臂；原先以為「踏板上方另一片平滑、有邊線的板」就是踏面本身的邊條 |
| S052 | 30 em 機的模盤水冷管路 | EP5 步驟 22（「只有要用水才接」）；EP31 p.3 平面圖（只標出預留的地面位置）；C52 p.27（30 em 只有螺塞 F-2920；水管 F-1477、F-1478 註明 42 em） | 30 em 標準機不裝水管 → 不做，零件表刪去原先的「模盤冷卻水管」 |
| S053 | 右前導引托架罩內弧形板（MG_HoodPlate）的名稱、料號與用途 | EP31 Figs. 6、9、12（只看得到外形）；C51-1 pp.102–103 | 已查到：就是字模庫的承接臂 I-5903（C51-1 pp.102–103），由模組 02 建模；原先另做的 MG_HoodPlate 不再需要 |
| S054 | 拱架左腿外側的插座盒、蛇皮管與接頭的料號、盒深、管線終點 | EP31 Fig. 10（唯一看得到的照片）；C51-1、C51-2、C52、EP31、EP5、LINE49、C56 的 OCR 全文搜尋 receptacle、outlet、conduit、BX | 沒有料號。4 吋圓盒、插座面距 1.5 吋、蓋板螺絲距 3.5 吋與照片比例吻合（B）；盒深約 .5–.6 吋由側壁露出的寬度推得；盒底螺絲、管線終點看不到，接到立柱頂板為推定（C） |
| S055 | 字體指示托架、刻度盤、指示桿、抬升凸輪操作鈕的料號 | C51-1、C51-2 OCR 全文搜尋「font distinguisher indicator」；C51-1 pp.102–103 | 只有分類器盒的 font distinguisher；指示件查無料號。操作桿為 I-5922（以文字頁為準，圖頁把 I-5919／I-5922 印反），操作鈕查無 |
| S056 | 升降機構尺寸（發條、萬向接頭、曲柄軸長、齒輪蓋、軸殼大頭螺絲） | C51-1 pp.118–133；LMP pp.344–346 | 有料號，沒有尺寸；依照片與空間推定（C） |
| S057 | 滾筒齒輪齒數、皮帶寬、間隔楔立桿彈簧 | C51-1 pp.2–19；LMP ch.3、p.86；EP31 Fig. 9 | 沒有數字；依照片推定（C） |
| S058 | 底座與支架鑄件照片看不到的部分：井的左右唇、左支架內肋、右台面底面、前面小孔的用途、#12 第三支腳螺栓的位置、踏板支桿的套座、立柱窗的上緣與展寬部分的外緣、鑄模齒輪臂直立螺絲與錐銷的 X／Y | EP31 p.3 平面圖、Figs. 1、2、5、6、7、9、10、11、13；實機 No. 62558 三張照片；The Linotype Line 1949 p.4；EP5 步驟 1–5、13、14、23、40；C52 pp.2–12、134–143；LMP ch.1、ch.2 插圖；WT（出口重量表，只有重量） | 都沒有底座或支架的尺寸圖。看得到的輪廓由標定照片量得（B），看不到的部分依相鄰零件的淨空推定（C）；EP5 有扣件的大小與支數，沒有位置 |
| S059 | 金屬盤（Metal Pan）的料號、板厚、圓角、鎖在底座上的方法 | C51-1、C51-2、C52、WT、配件目錄 56 的 OCR 全文搜尋「metal pan」「slug pan」「metal tray」；EP31、EP31 的 32 型版、EP5 的步驟文字；EP31 Fig. 5、LINE49 p.4 | 三本裝機說明只有一句「裝上底座左側」；目錄沒有列；照片看得到外形，看不到螺絲或掛勾 |
| S060 | 緩衝指托架（Assembler Slide Roll Bracket，D-4351）鎖在哪裡、幾支螺絲 | C51-2 pp.236–237 零件表與圖；EP31、EP32、EP5 步驟 31「Assemble Spaceband Buffer」；LinotypeFinishingProcedure；WT 拆解步驟 32、33；Harding & Loomis 1958 全文搜尋「slide roll(er) bracket」「spaceband buffer」 | 裝機說明只寫緩衝指裝在托架上；Harding & Loomis 寫托架在升降架的右下方，拆升降架前要先拿掉，另一段講 Intertype 的同一件是兩支螺絲。沒有位置尺寸，鎖點為推定（C） |
| S070 | 停止 pawl 拉桿的樞銷（`MG_PawlRodPin`）與抬升凸輪板的銷（`MG_LiftCamPin`）在 31 型的料號、直徑、數量 | C51-1 p.96–97、p.110–111、p.130–131 頁面影像逐列看過；`research/raw/archive` 全部文字檔搜尋「lifting bar cam pin」「pawl lever rod pin」 | p.131 只列這支銷的開口銷 B-584，沒有銷本身；p.97 的 I-3223（Magazine lifting bar cam pin）只標 5·29·30 型，沒有 31·32 型的件；全文搜尋沒有別的結果。直徑、數量依圖版與孔位推定（C） |
| S071 | EP31 步驟 73 的「Stop Lever 9」（Fig. 7）是哪一個料號 | C51-1 p.110–111 頁面影像；`research/raw/archive` 全部文字檔搜尋「locating block support lever」「I-5398」「Stop Lever」；EP31 Fig. 7 掃描 | EP31 只用標號，沒有料號。p.111 同一軸上 31 型可用的桿有 I-5398／I-5399（總成 I-5829，用到序號 61348）與 I-8000（總成 I-8019，從序號 61349 起）；實機序號 62558 在 61349 之後，所以取 I-8000，屬推定（C） |
| S072 | 拉桿下托架 I-4928 的螺絲 F-244、定位銷 F-723、調整螺絲 BB-175 與螺帽 I-186 各用幾支、裝在哪裡 | C51-1 p.126–127 頁面影像；`research/raw` 全部文字檔搜尋「tie rod」「elevating shaft bracket」；EP31、EP5、EP32 安裝步驟；拆機表步驟 38–39；EP31 Fig. 11 放大 | 目錄只列料號與規格，沒有數量；安裝步驟只寫「assemble Tie Rod 14」；拆機表只寫上下端的翼形銷。p.126 的托架圖看得到約六個孔，Fig. 11 的托架在暗處，孔看不清楚。數量與位置照圖上的孔推定（C） |
| S080 | 驅動軸（C-1477）的直徑，以及右軸承 A-600 右端到驅動輪輪轂之間約 2.75 吋怎麼補（軸承長、輪轂長或另有軸環） | C52 p.128–131 頁面影像（C-1188、C-1477、C-1478、C-2202、A-600）；EP31 Figs. 1、2、6、11；EP31、EP5 裝離合器與馬達的步驟；`research/raw` 全部文字檔搜尋「driving shaft」 | 沒有印尺寸。以齒輪外徑、小齒輪外徑、螺栓孔與銷長為比例，軸徑得 1.2–1.75，取 1 1/2（B）；軸承長得 2.2–2.5，取 2.44（B）。Fig. 1 的主軸在兩者之間看不到軸環，剩下的長度給輪轂（C），比 C-2202 圖的長徑比（約 4–4.8 吋）略長 |
| S081 | 平皮帶惰輪 C-1620–C-1624 在全 90 槽的 Model 31 有沒有裝 | C52 p.134–135；潤滑手冊與 General Maintenance I 的加油點表第 81 點；EP31 裝中間軸與皮帶的步驟、Figs. 6、11 | 加油點表寫「Intermediate Shaft Driving Belt Idler Pulley Oil Cup (72-90 machines)」，只給 72-90 兩用機；EP31 的步驟沒有提惰輪，照片看得到的下股也沒有。C52 只列 Models 29–36，沒有分槽數。全 90 版不裝（B） |
| S082 | 噴口溫控盒的兩條軟管從底座前面到井、在井內到鍋與控制箱之間怎麼走 | EP31、EP32、EP5、Micro-Therm 手冊、LINE49、C52、Harding & Loomis、General Maintenance III、IV、Linotype Weights 的全文搜尋「conduit」「flexible tube／cable／hose」「BX cable」「thermostat tube／cable／lead」；EP31 Figs. 2、5、6、12、LINE49 p.4、實機正面照看圖 | LINE49 p.4 與 EP31 Fig. 12 看得到盒子左端接兩條軟管，一路往左上升，到 X 16 吋附近被鍵盤前橫桿擋住（B）。2026-12-24 補：Figs. 5、12 在方箱左端的背後、立柱前腳底下又看到兩條管斜著進井口（B），所以中間一段走在方箱前壁背後；越過前壁的位置取方箱右邊的空隙（C）。井內沒有圖或文字。EP31 Fig. 2 有兩條軟管跨過底座左梁，但那是控制箱還沒裝上的狀態。井內走線依淨空推定（C） |
| S083 | 實機照（62558 號）組字升降架上方那條白色長條是什麼 | C51-2 p.234–278 的圖版與 p.239、253、255、257、265 名稱表；C51-1 p.220–229；C52 pp.2–15A；三張原圖放大。C51-2 p.280 以後、C52 p.16 以後沒有查 | 最像的是長手指座鎖定爪的操作凸輪 D-5500（C51-2 p.254），但高度、兩個孔與右端往下折的部分都不符；C51-1 p.220 的組合照同一位置沒有這條。該機裝有自動排齊附件，可能是附件的零件，沒有證據。沒有做 |
| S084 | 面板架左端橋接匣後壁上第二個孔 (−9.02, 40.66) 與後壁的背面形狀 | C51-1 p.220–221、C51-2 p.252–253 圖版與名稱表；三張實機照片 | 孔在實機正面、左側照與 p.220 都看得到，名稱表沒有對應的螺絲或銷；背面沒有照片。照位置開孔，用途不寫；壁厚與螺栓凸台高度由 E-90 的長度推得（C） |
| S085 | 拱架上梁前面兩個水滴形凸台的六角螺栓（X 10.84、29.73）是做什麼用的、多長 | 三張實機照片；EP31、EP5、WT、Harding & Loomis、C51、C52 全文搜尋「distributor bracket」「light holder」「lamp」「hoist」；C51-2 p.304–309 圖版 | 沒有文字提到。實機左邊那支鎖著後加的給錠機吊架，右邊那支空鎖著；電燈座（WT、EP31）是裝在中間通道上，不是這裡。先前依 EP5 步驟 40（5 型）把它當成分類器梁的固定螺栓，現在改正：31 型的梁用 G-3819、G-4029，鎖在兩腿內角的凸耳。螺栓頭的大小由照片量得，長度 1 吋是推定（C） |
| S086 | 收鉛條盤的前緣導條是不是 E-1279（Galley rail, assembled，帶兩顆鈕 E-859） | C52 p.76 圖版與 p.77 名稱表；LMP p.230 Fig. 4-16；C56 p.25；EP31 Fig. 5、LINE49 p.4、實機正面與左側照放大 | 不能認定，不給料號。是的理由：E-2051 是組件照，前緣有立邊，p.77 只列一支導條。不是的理由：E-1279 兩鈕間距約 384 像素，與盤上兩個鑰匙孔的間距約 372 像素相近（圖版縮成 2000 寬量），孔在盤中段而且照片上是空的；實機導條看不到鈕，也看不到 E-1279 右端的窄舌。截面、長度與右端四個小孔依實機照（B），固定方式看不到 |
| S087 | 字模護擋 G-4041（爪 G-4034、托架 G-4040、螺絲 I-5036）鎖在哪裡、爪多長 | C51-2 p.286 圖版與 p.287 名稱表；Finishing Procedure p.50 第 5 項；LMP 第 18 章；EP31、LINE49、Harding & Loomis、WT 全文搜尋「matrix guard」「guard pawl」；三張實機照片 | 圖版只有單獨的組件，沒有裝在機器上的圖；照片看不到。Finishing Procedure 寫推桿在正常位置時爪離護罩端 .010–.030、推桿離開時爪應自由進入護罩的槽，所以它跟推桿連動、不碰字模。鎖在左螺桿座 G-3567 前面、爪朝右是推定（C）；方向照圖版。爪尾為了伸到護罩左端，比圖版比例長 .2 吋 |
| S088 | 字體辨別器（G-614、G-2872、G-2873、G-3193、G-1806）的安裝位置，以及和 02 指示桿的連動 | C51-2 p.284、286 圖版；LMP 第 18 章 pp.250–261；Finishing Procedure pp.48–51；UMI66 p.17（各號字體缺口的位置圖） | 裝在兩條下軌右端之間、抬升片的左邊有文字與圖版依據（B）。柱的高低與螺絲位置由圖版比例推得。和指示桿 G-1069 那一組的接法查不到尺寸，模型裡指示桿上端構不到柱，沒有接。UMI66 的缺口離字模中心 .019–.147，模型 matrix.py 的缺口在 .0385，不對應任何一號 |
| S089 | 沒有尺寸的彈簧與止擋：G-439、G-3318、G-243、G-2389、G-4037、G-3190、G-155 | C51-2 p.282–287；Table 29（p.408–411）彈簧表；Finishing Procedure pp.48–51；Harding & Loomis p.237；LMP p.251 | Table 29 有 G-432、G-98，沒有這幾個。文字只說明用途：前上軌彈簧片輕觸字模但不妨礙前進、止擋 G-3190 的高度要對到凸輪最高點、辨別器彈簧把柱往後拉。線徑、圈數、板厚照圖版比例推定（C） |
| S090 | E-194 垂直調整螺絲、G-3566 導鍵、G-179 定時銷、D-1012 止銷的位置 | C51-2 p.304、306 總成圖，p.308、310 零件圖，p.309、311 名稱表；LMP 第 18 章與 Fig. 7-18；EP31 | 尺寸在名稱表（E-194、G-179、D-1012），位置只有圖版可量。E-194 直立在梁前面可由 p.304 讀出，尖端頂住齒軌上緣是推定（C）；導鍵的槽在 G-3567、G-3568 背面看得到，高度 C；G-179 的方位、D-1012 在停止環裡的弧槽是推定（C） |
| S091 | A-833（托座墊蓋）、A-824＋A-672（小名牌與鉚釘）裝在哪裡 | C51-2 p.304、306、308 圖版，p.309 名稱表；三張實機照片；EP31、LMP 全文搜尋「pad cover」「name plate」 | 名稱表有列，圖版沒有畫出裝在機器上的樣子，照片也認不出來。沒有做 |
| S092 | G-1548（停止塊凸緣，左）的機型 | C51-2 p.304、306 總成圖；p.332 圖版與 p.333 名稱表 | 名稱表機型欄只列 5·29·30，但 31 型總成 G-2381（p.304）與 32 型（p.306）的圖都標 G-1548，它的螺絲 G-354 也列到 31·32。照圖採用 G-1548，名稱表這一列視為漏列。分類箱後板長銷 D-973 有列、位置查不到，也沒有做 |
| S093 | 庫框定位銷 I-5026（＋H-177）與字模庫定位片 I-440（＋H-192）裝在哪裡 | C51-1 p.94 圖版、p.95 名稱表；EP31 Figs. 6、7、8、10、11、p.20、28；5 型安裝說明；三張實機照片 | 圖版只有單件。Fig. 6 右側的圓筒軸線沿坡向，量得 s 約 21.0–22.35、離所屬庫面約 −2.1；Fig. 10 左側同一位置有帶開槽螺絲的凸座，合 I-5026＋H-177（s、n 為 B，X 與接觸對象為 C）。Fig. 6 旁邊那片窄片約 .3×1.15、相對庫面斜 27 度，大小形狀不合 I-440，不採用；I-440 的位置照片不能確認，依舌片外形放在第三支橫條前緣（C）。I-440 的固定螺絲名稱表沒有列 |
| S094 | 停靠柱 I-5027、I-5036、調整螺絲 I-2684、水平調整螺絲 I-3878、停靠片 I-5873–5876、墊鈕 I-6728 的位置與尺寸 | C51-1 pp.94–97；EP31 p.20、28、Figs. 6、7、8、10、11；`LinotypeWeightsForExport` 的「Model #31 Factory Strip」；8 型安裝說明第 33 步；三張實機照片 | I-5036 有文字：EP31 p.28「screwed to Frames through Escapements」，拆箱手冊寫最上面的擒縱座拆 2 支螺絲，第二、三、最下面各拆 2 支六角間隔螺絲，所以是頭朝上鎖在下面三框、托住上一框（B；沿 s 的位置 C）。其餘只有單件：料號、機型、螺絲與銷的尺寸有列，柱與片由圖版以同頁有印尺寸的螺絲為比例尺量；位置由「中、上框有柱、下框有片與墊鈕」推定為上框的腳坐在下框（C） |
| S095 | 抬升凸輪軸止動環（I-3202、3618、5895、5936）、停靠柱 I-6069、止動螺絲 E-527、擋條 I-3197 的方位與接觸對象 | C51-1 pp.96–97 總成圖 I-5896、I-5939 與單件圖；EP31 全文搜尋「lifting bar」「cam stop」 | 環在軸兩端、銷各一支、凸輪板上的螺絲孔位置有圖（B）。桿的角度、I-6069 裝在左側臂外面、I-3197 擋抬升條是推定（C）；E-527 頂住什麼查不到。`LinotypeFinishingProcedure` 的「MAGAZINE FRAME」一節提到抬升凸輪與停靠螺絲（I-9027、I-8319、D-69），但標明是 Comet，料號也不同，不採用 |
| S096 | 導板的鍵 I-5375、調整塊 I-5681、調整銷 I-5846、調整螺絲 I-5683、定位銷 A-118／I-1079 怎麼裝 | C51-1 pp.96–97 圖版（I-5892 每個槽底有一個孔、板寬約 2.3 吋）；EP31 p.20、28、Fig. 8 的 24、25 號 | 槽底的孔與板寬合「短柄＋銷 1.22＋螺絲 .37」，所以調整塊由前往後推鍵；鍵長 1.74 遠大於槽深 .6，所以鍵橫穿側臂（C）。模型的導板受抬升凸輪軸與分框桿限制只有約 2 吋寬，銷縮成 .85 吋。I-1079 用在哪個孔查不到 |
| S097 | 抬升條鉸銷 I-3198＋螺絲 E-145、抬升件彈簧 I-3231＋螺絲 G-119、導軌螺絲 F-689／I-5842＋墊圈 H-457 | C51-1 pp.92–97、110–111 圖版與名稱表；EP31、WT、LMP 全文搜尋「hinge pin」「elevating piece」「guide rail」 | I-3198 鉸接的對象、I-3231 壓住的「elevating piece」都沒有圖或文字說明。導軌本體 I-5837／5838 只標 29·30，31 型沒有可鎖的件。全部沒有做 |
| S098 | 右下庫框止動柱 I-1028 頂住什麼 | C51-1 p.94、96 圖版與 p.97 名稱表；EP31 p.20、28、Fig. 8（右前托架 3 與調整塊 2） | 只知道是最下框右側一支 5/16×.66 的柱。Fig. 8 的側面調整塊 2 直接頂庫框鑄件的凸塊，沒有畫出柱。接觸對象查不到，沒有做 |

## 三、時序（timing.csv）搜尋

| 編號 | 查詢字串或位置 | 結果 |
|---|---|---|
| T01 | WebSearch `linotype cam timing chart degrees main cam shaft` | 無角度資料 |
| T02 | WebSearch `linotype main cam diagram first elevator cam vise closing cam justification cam contour patent` | 數件專利，無時序圖 |
| T03 | WebSearch `linotype machine cycle timing cam shaft revolution seconds per line "lines per minute" Model 31 cam speed` | 只有週期速度 |
| T04 | WebSearch（extended）`"linotype" patent "timing diagram" OR "timing chart" main cam shaft "degrees" first elevator casting pump plunger` | 無時序圖 |
| T05 | WebSearch `circuitousroot linotype main cams cam shaft contour drawing Mergenthaler cams timing` | 只有鑄字機凸輪文章，不適用 |
| T06 | WebSearch `metaltype linotype main cams timing sequence cam number justification casting ejecting revolution of cams` | 得 Intertype 1929 手冊 |
| T07 | WebSearch `Legros Grant "Typographical Printing-Surfaces" linotype cams diagram` | 改由 archive.org 全文取得順序與轉速 |
| T08 | WebSearch `Linotype Setzmaschine Exzenter Kurvendiagramm Hauptwelle Grad Arbeitsdiagramm` | 無 |
| T09 | WebSearch `Intertype OR Linotype patent slug casting machine "degrees" main cam shaft rotation high speed cam` | 無 |
| T10 | WebSearch `linotype.org OR metaltype.co.uk forum linotype cam "degrees" OR "timing diagram"` | 無 |
| T11 | WebSearch `"Linotype" "Model 31" "lines per minute" Blue Streak speed` | 無 Model 31 專屬速度 |
| T12 | WebSearch `Linotype mold turning cam segment teeth "mold disk" three-quarter turn patent cam` | 無主軸角度 |
| T13 | WebSearch `site:circuitousroot.com linotype cams "timing" OR "cam"` | 無專頁 |
| T14 | WebSearch `Intertype high speed "Monarch" OR "Comet" linecasting machine patent main cams contours cycle` | 無 |
| T15 | Google Patents 8 件（US436532、US734746、US816841、US838064、US1107399、US2112177、US2683525、US2846055）說明書文字 | 沒有主軸時序角度；附圖沒有看 |
| T16 | archive.org 全文檢索 degree、rpm、timing、dwell（L&G、TTS、SV47、Thompson、瑞典文手冊等） | 只有順序與轉速，沒有角度 |
| T17 | INT Figs. 168–175、GM3 p.17 圖面量測 | 得 first elevator、second elevator、mold cam、mold turning、pot 的輪廓角度（±10–20°），屬其他廠牌或相對角度 |
