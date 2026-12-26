# 12 原廠型錄與零件表的缺口（型錄有、模型沒有）

盤點日期 2026-12-25。只盤點，沒有改模型與零件表。

**來源**

- `C51-1`＝Catalog 51 Part 1（掃描頁 `research/refimg/scan/c51a/pNNN.jpg`，印刷頁＝NNN−10）
- `C51-2`＝Catalog 51 Part 2（`c51b/pNNN.jpg`，印刷頁＝NNN+233）
- `C52`＝Catalog 52（`c52/pNNN.jpg`；NNN≤25 → −10，26／27 → 15A／15B，28–67 → −12，≥68 → −18）
- `EP31`＝Model 31 裝配程序；步驟編號用 `research/notes/01_overall_erection.md` 的編號。圖號取自 EP31 文字，沒有逐圖重看。
- 比對對象：`bom/*.csv` 的「原廠料號」欄，再查備註、來源等其他欄與中文名稱。

**讀法**

- 頁碼一律是印刷頁。文字頁在奇數頁、單件照在對頁（偶數頁）。
- 英文名稱照型錄抄，太長的把主詞省略。尺寸是 `[原文]`，型錄沒印的寫「未印」。
- 「裝在哪」由零件名稱與單件照判讀 `[轉述]`；型錄大多只有單件照，有組立圖引線才寫組立圖頁碼。
- 大小：大＝超過 3 吋、中＝約 1–3 吋、小＝1 吋以下。`[看圖]` 型錄每件的縮放比例不同，所以用相配零件的尺寸或印出的尺寸推，把握程度中等，不能當建模尺寸。
- 外露：沒有組立圖或照片證據就寫「不明」。
- 最後一欄：
  - **漏**＝零件表與文件都沒有。
  - **漏（已記）**＝零件表沒有，但專案文件已寫明未做，不是新發現。
  - **疑似已做**＝名稱或外形對得上某個物件，不計入漏件數。
- 同一零件的左右件、不同機號版本合成一列，算一件。
- 「僅 OCR」＝料號只由文字頁的 OCR 讀出，沒有在單件照上再核對。
- 小五金（螺絲、銷、墊圈、螺帽、鉚釘）集中列在各表下方，不計入漏件數；零件表用 `KB_Screw`、`CA_Screw` 等彙總列帶過，無法逐件判定。

## 結果

核對 119 頁、6204 列，其中適用 31 型 4733 列（另有 105 列機型欄讀不清）。範圍與沒核對的頁見第五節。

| | 大 | 中 | 小 | 合計 |
|---|---|---|---|---|
| 漏（新發現） | 51 | 91 | 39 | 181 |
| 漏（文件已記） | 11 | 12 | 12 | 35 |
| 合計 | 62 | 103 | 51 | 216 |
| 疑似已做（不計入漏件） | 17 | 14 | 1 | 32 |

零件表比對的是 2026-12-25 00:56 的 `bom/`。

單位是下面各表的「列」，一列是一個零件或一組一起裝的零件（左右件、機號別版、配套的銷與彈簧合成一列），不是料號數。小五金沒有逐件比對，不在數字裡。

## 最值得先補的 20 件

全部是零件表沒有的件。排序依「大件、外露、會動」。大多數件沒有印尺寸，動手前要先用照片定位置與大小。

| # | 料號 | 名稱 | 理由 | 證據 |
|---|---|---|---|---|
| 1 | D-4413 | 組字升降架護板 | 正面大片外露，已由主控在照片上確認 | C51-2 p.242–243 |
| 2 | J-3078 | 固定前導片座 | 約與字模庫同寬的弧形長罩，左右托架都做了，中間這件沒有 | C51-1 p.154–155；EP31 Fig. 12 的 9 號 |
| 3 | BB-212、BB-215、BB-598、BB-219、BB-558 | 泵桿停止桿、托架與操作桿一組 | EP31 有寫裝配步驟，31 型確定有；會動。已做的 `JU_PumpStop*` 是並存的另一組（safety stop） | C52 p.108–109；EP31 步驟 50–51、Fig. 2 的 13、16、21 號 |
| 4 | D-1453、D-670 | 升降架 em 標尺與滑動指針 | 標尺全長外露，指針可滑動；和 1 號同一處，可一起做 | C51-2 p.244–247 |
| 5 | A-1012 | 模盤傳動齒輪罩 | 單一大罩，會改變機器側面外觀 | C52 p.24–25 |
| 6 | I-5852 | 庫框字模護板（鉸接兩片） | `MG_MatrixGuard` 掛了這個料號，但裝法是另一件 I-5421，所以這件實際沒做 | C51-1 p.92–93、108–109；EP31 步驟 141 |
| 7 | J-2428 | 擒縱蓋（90 字） | 字模庫下端的全寬蓋板，每個庫一片 | C51-1 p.84–85 |
| 8 | E-1854 | 第一升降後夾板護板 | 夾板外側的長護板，隨滑座上下 | C52 p.6–7、16–17 |
| 9 | H-2362 | 鍵桿護板 | 折三段的寬護板，幾乎和鍵盤同寬 | C51-1 p.18–19 |
| 10 | F-883、F-4602 | 鑄模前、後擦拭組 | 前面是會動的桿，後面是托架；模型只有一片毛氈 | C52 p.48–49；後面那組見 EP31 步驟 68、Fig. 2 的 29 號 |
| 11 | I-5837、I-5838 | 最下層庫框導軌（左右） | 左右各一條長板，和已做的 `MG_FrameGuide` 不同件 | C51-1 p.116–117、154 |
| 12 | I-5924、I-5933 | 庫框側導滾輪座（左右） | 大托架加滾輪，庫框靠它左右定位 | C51-1 p.116–117 |
| 13 | I-4921–I-4923 | 升降連接軸的齒式聯軸器 | 版本不符：EP31 的 31 型有聯軸器（兩段軸），模型用一段軸 I-5847；會轉 | C51-1 p.118、124–125；EP31 步驟 98、Fig. 6 的 11 號 |
| 14 | I-447（或 I-7959） | 字模庫刻度尺（90 字） | 庫框前緣的全寬標尺 | C51-1 p.92–93 |
| 15 | D-3317 | 組字入口板導條 | 入口下板斜邊的長條，在機器正面 | C51-1 p.202–203 |
| 16 | J-1778 | 擒縱護板 | 擒縱座前方的全寬薄板 | C51-1 p.76–77 |
| 17 | D-2210 | 長 duplex rail 操作桿的連桿 | 操作桿已做，傳動的長桿沒有，會動 | C51-2 p.248–249 |
| 18 | B-777、B-641（連同 B-776） | 推鉛條桿停止件與鉛條緩衝 | 鉛條推到底時的止點與緩衝，會動 | C52 p.78–79 |
| 19 | D-3287、D-5143 | 升降架閘門把手與 pawl | 把手外露，pawl 會動；和 1、4 號同一處 | C51-2 p.244–245 |
| 20 | H-2369 | 鍵盤背板 | 與鍵盤同寬的大板；外露與否不明 | C51-1 p.4–5 |

候補：I-6661／I-6662 升降滑柱護板、D-5488／D-5491 長指座快鎖組、C-1513 馬達電纜。

**文件已記、體積或功能也重要的**（不是新發現，不佔上面名額）：

- 庫框定位塊整組 I-5366／I-5370、I-5832／I-5833、I-5834／I-6116、I-5398／I-5399：`docs/segment2c.md` 已裁定要做。
- 鍵盤凸輪蓋 H-2441、H-3765：大件。
- 擒縱桿安全鎖定軸 J-4811：型錄標 31 型專用，照片看不出接法。
- 模滑座安全止動連桿 F-7570、F-7573；推出片標尺桿 F-1503（EP31 步驟 136 有寫裝在哪）；安全滑片 BB-705、BB-687；左承接臂連桿 I-5914 與安全閂 I-6010。

**順帶發現，請主控判斷**（本筆記沒有改任何表）：

- `MG_MatrixGuard` 的名稱與裝法對應 I-5421，料號卻是 I-5852（見第 6 件）。
- `KB_Body` 的料號 H-2279 在型錄是板件總成，鍵盤座本體是 A-722。
- 可能可補的料號：`CA_ControlBox` F-8057／F-8070、`CA_PotCover` F-3640、`MG_GuardSupport` I-5419／I-5420、`KB_KeyrodBracketR` H-2831。只依名稱與單件照比對，補之前要再核對外形。
- 惰輪組 C-1620–C-1624 在 C52 p.135 的機型括號含 31，和先前「不裝」的理由不一致。

---

## 一、C51-1（印刷頁 1–235 中標題列含 31 的頁）

### 1.1 鍵盤本體（p.5，適用 5-29-30-31-32）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 5 | H-2369 | Keyboard back plate | 未印 | 4 | 鍵盤本體背面，多排斜槽的長板 | 大 | 不明 | 漏 |
| 5 | H-221、H-1241 | Keyboard partition plate；bracket | 未印 | 4 | 本體內，和左右側板平行的隔板與角片 | 大 | 否（在本體內） | 漏 |
| 5 | H-152 | Keyboard side plate bracket | 未印 | 4 | 側板接座 | 中 | 不明 | 漏 |
| 5 | H-1080、H-1082、H-1083、H-2480 | Cam rubber roll shaft bracket（前後、左右） | 未印 | 4 | 滾筒軸兩端 | 中 | 不明 | 疑似已做：`KB_RollBearing`（簡化） |
| 5 | A-722 | Keyboard frame | 未印 | 4 | 鍵盤底座鑄件，帶三角開窗 | 大 | 不明 | 疑似已做：`KB_Body`（料號記成 H-2279，那是板件組） |
| 5 | H-2367、H-1767 | Key lever locking plate latch；spring | 未印 | 4 | 鍵桿鎖板 H-2368 旁 | 中 | 不明 | 漏 |
| 5 | H-1482 | Keyboard post key | 未印 | 4 | 支柱 H-2481／2482 | 小 | 否 | 漏 |
| 5 | A-885 | Locking screw hole cover | 未印 | 4 | 鎖定螺絲孔 | 小 | 是（孔蓋） | 漏 |

小五金：F-112 14-24×3/8"、H-602 3/8-16×2 1/4"、H-2220 銷 3/16"×1 15/32"、H-184／H-2309 鉚釘、H-1768、H-2361、H-4446、H-2263、襯套 H-4770。

### 1.2 稿架與升降架手柄定位（p.7，適用 5-29-30-31-32）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 7 | J-146、J-142、J-1241 | Copy holder rod；rod bracket l.h.、r.h. | 未印 | 6 | 稿架托板上的橫桿與兩端托座 | 大 | 是（稿架） | 漏 |
| 7 | J-4774、J-254、J-145 | Copy holder finger hinge rod；pin；spring | 未印 | 6 | 稿夾鉸鏈 | 大 | 是（稿架） | 疑似已做：`KB_CopyClip`、`KB_CopyClipWire`（彈簧與桿未分件） |
| 7 | J-4790、J-4776–J-4780 | Support bracket、swivel clevis、link、clevis、clamp | 未印 | 6 | 稿架支架 | 大 | 是（稿架） | 疑似已做：`KB_CopyTrayArm`（簡化成彎桿） |
| 7 | J-4781–J-4786 | Support adjusting screw、pin、plug、thumb screw | J-4784 1/4-20×9/16" | 6 | 支架關節的手擰螺絲 | 中 | 是（稿架） | 漏 |
| 7 | I-3552、I-3553、I-3554、D-84 | Assembling elevator lever detent；knob；spring | 未印 | 6 | 升降架手柄的定位銷 | 小 | 不明 | 漏 |

小五金：D-404 1/16"×3/8"、J-141、J-4775 鉚釘、F-2438、J-4791（圖上註 1" long）。

### 1.3 鍵桿、滾筒、凸輪架（p.11、13、15、17，適用 5-29-30-31-32）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 11 | H-2592、H-2593 | Spaceband key locking bar bracket；locking bar | 未印 | 僅 OCR | 間隔楔鍵旁 | 中 | 不明 | 漏 |
| 11 | H-46 | Spaceband key bar arm spring | 未印 | 52（同號） | 間隔楔立桿臂 | 中 | 否 | 漏 |
| 11 | H-490、H-758 | Fulcrum rod keeper；hinge rod collar | 未印 | 僅 OCR | 鍵桿支桿、間隔楔鍵鉸桿端部 | 小 | 否 | 漏 |
| 13 | H-125、H-79、H-182 | Roll shaft pulley friction collar；spring；pin | 銷 .105×13/16 | 12 | 滾筒皮帶輪內的摩擦片組 | 小 | 否 | 漏 |
| 13 | H-122、H-2467 | Roll shaft bushing；oil collar | 未印 | 12 | 滾筒軸承 | 中 | 否 | 漏 |
| 15 | H-767、H-768 | Cam yoke guide plate, front、back | 未印 | 14 | 凸輪架框側面的長槽板 | 大 | 不明 | 漏 |
| 15 | H-788、H-789 | Trigger hinge bar, front、back, assembled | 未印 | 14 | trigger 的鉸接條 | 大 | 不明 | 疑似已做：`KB_HingeStrip`（只有凸輪架那一條；這條用途要再核對） |
| 15 | H-3964、H-792 | Trigger hinge bracket；hinge rod lug | 未印 | 14 | 凸輪架框兩端 | 小 | 不明 | 漏 |
| 17 | H-2441、H-3765（前件另有 H-4057） | Keyboard cam cover, back、front | 未印 | 16 | 蓋住前後凸輪架的長罩板 | 大 | 裝上時是；EP31 Fig. 12 拍的是拿掉的狀態（`docs/modules/01.md`） | 漏（已記） |
| 17 | H-2432、H-2435 | Cam spring plunger；yoke spring | 未印 | 16 | 彈簧條 `KB_SpringStrip` 內，每鍵一組 | 小 | 否 | 漏（已記） |
| 17 | H-2433、H-2434 | Spring bar hinge r.h.、l.h. | 未印 | 16 | 彈簧條兩端 | 小 | 否 | 漏（已記） |
| 17 | H-2449、H-2450 | Spring bar, front、back, assembled | 未印 | 16 | 彈簧條總成 | 大 | 不明 | 疑似已做：`KB_SpringStrip` |

小五金：D-120 4-48×.145"、D-940、H-170、H-171、H-4438 8-32×5/8"、J-804、D-2739。

### 1.4 鍵桿立桿導架（p.19，適用 5-29-30-31-32）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 19 | H-2362、H-2363 | Key bar shield；shield clip | 未印 | 18 | 折三段的寬護板，蓋住立桿前面 | 大 | 不明（護板，可能外露） | 漏 |
| 19 | H-2364、H-2365 | Key bar frame end piece l.h.、r.h. | 未印 | 18 | 立桿導架兩端 | 中 | 不明 | 漏 |
| 19 | H-2262、H-2271 | Key bar banking bar, upper、lower | 未印 | 18 | 立桿導架，全寬 | 大 | 不明 | 漏 |
| 19 | H-2283 | Key bar frame connecting bar | 未印 | 18 | 立桿導架，全寬 | 大 | 不明 | 漏 |
| 19 | H-2484（總成 H-2580） | Keyboard rod guide, lower | 未印 | 18 | 短鍵桿下端的梳板，全寬 | 大 | 不明 | 漏 |
| 19 | H-2485 | Keyboard rod, short, guide bar | 未印 | 18 | 短鍵桿 | 大 | 不明 | 漏 |
| 19 | H-2486 | Keyboard rod banking bar, lower | 未印 | 18 | 短鍵桿下端 | 大 | 不明 | 漏 |

小五金：D-159 8-32×3/16"、D-1574 10-32×1/2"、E-922 5/16-18×1 5/16"、E-1589 8-32×11/32"、F-1991 8-32×3/4"、H-207 8-32×1/4"、H-2285、J-479 3/32"×3/8"。

### 1.5 長鍵桿框（p.53，適用 5-31-32）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 53 | H-4453（或 H-4196） | Keyboard rod guide, upper, support | 未印 | 52 | 長鍵桿上導板下的橫樑 | 大 | 不明 | 漏 |
| 53 | H-2517 | Rod, long, frame extension | 未印 | 52 | 長鍵桿框 | 大 | 不明 | 漏 |
| 53 | H-2519、H-2520 | Banking bar, upper；supporting strip | 未印 | 52 | 長鍵桿框，全寬 | 大 | 不明 | 漏 |
| 53 | H-4455（或 H-4082） | Keyboard rod spring hook strip | 未印 | 52 | 鍵桿彈簧的掛條，全寬 | 大 | 不明 | 漏 |
| 53 | H-3582 | Keyboard rod spring | 未印 | 52 | 每支長鍵桿一條 | 中 | 不明 | 漏（數量多） |
| 53 | H-3799 | Rod guide, upper, strip | 未印 | 52 | 上導板 | 大 | 不明 | 漏 |
| 53 | H-3796 | Rod, long, frame spacer | 未印 | 52 | 框架 | 中 | 否 | 漏 |
| 53 | H-2831 | Rod, long, frame bracket, r.h. | 未印 | 52 | 框架右上角 | 中 | 不明 | 疑似已做：`KB_KeyrodBracketR`（該物件料號查不到） |
| 53 | H-46、H-165、H-1516 | Spaceband lever key rod spring；hook；connection | 未印 | 52 | 間隔楔直立連桿 | 中 | 不明 | 疑似已做：`KB_SpacebandRodSpring`；鉤與接頭未做 |

小五金：D-101 4-48×3/16"、D-145 1/8"×5/8"、D-332 1/8"×3/4"、D-965 5/32"×1/2"、D-1231 10-32×5/8"、E-1024 1/4-24×3/4"、E-2615 1/4-24×1"、F-229 3/32"×9/16"、F-4797 1/8"×3/4"、G-1635 6-48×7/16"、H-3800 8-32×1 5/16"、H-4036、H-4037、I-2430 3/16"×9/16"、J-176 1/8"×9/16"。

### 1.6 擒縱桿與擒縱（p.73、77）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 73 | J-4811 | Escapement lever safety locking shaft | 未印；圖註 (31) | 72 | 橫過擒縱桿導架，兩端壓扁 | 大 | 不明 | 漏（已記，`docs/modules/02.md` 待辦「照片看不出接法」；連桿 J-4817 `MG_LockLink` 已做） |
| 73 | J-4812、J-4813 | Safety locking shaft lever r.h.、l.h. | 未印 | 72 | 鎖軸兩端 | 中 | 不明 | 漏（已記，同上） |
| 73 | J-5650 | Escapement lever banking strip | 未印 | 72 | 擒縱桿導架，全寬 | 大 | 不明 | 漏 |
| 73 | J-6217 | Escapement lever cover bar bracket | 未印 | 72 | 擒縱桿護蓋 J-6263 的橫條 | 中 | 不明 | 漏 |
| 73 | J-4808、J-4809、J-4715 | Guide fulcrum pin r.h.、l.h.；adjusting bushing | .440"×1 5/16"；.440"×15/16" | 72 | 導架兩端支點 | 中 | 不明 | 漏 |
| 73 | J-5643、J-5644 | Escapement lever guide, long、short（機號 52742 以後） | 未印 | 72 | 擒縱桿梳板 | 大 | 不明 | 疑似已做：`MG_LeverComb`（舊版 J-4806／J-4814） |
| 77 | J-1778 | Escapement guard | 未印 | 76 | 擒縱座前方，全寬薄板 | 大 | 不明（字模庫下端，可能外露） | 漏 |
| 77 | J-3149 | Escapement spring bar | 未印 | 76 | 擒縱座，帶開窗的全寬板 | 大 | 不明 | 漏 |
| 77 | J-1747 | Verge partition rack, assembled | 未印 | 76 | 擒縱座，全寬齒條 | 大 | 否 | 漏 |
| 77 | J-337 | Verge partition locking rod | 未印 | 76 | 擒縱座，全寬圓桿 | 大 | 否 | 漏 |
| 77 | J-2430 | Escapement verge partition | 未印 | 76 | 各擒縱叉之間 | 小 | 否 | 漏（數量多） |
| 77 | J-1318 | Escapement verge plunger | 未印 | 76 | 擒縱叉，每槽一件 | 小 | 否 | 漏（數量多） |
| 77 | J-5549、J-5550、D-84 | End piece pawl；adjusting screw；spring | 未印 | 76 | 擒縱座左端件 | 中 | 不明 | 漏 |

小五金：D-99 8-32×3/8"、F-370 1/4-20×3/4"、G-308 1/4-24×7/16"、G-1934 5/32"×.836"、J-4716 1/4-24×21/32"、J-6223 8-32×1 7/16"、J-5518 1/4-24×1/2"、J-4709／J-5526（擒縱座螺絲，圖上是長六角柱）、C-116 1/4"×11/16"。

### 1.7 字模庫（p.83、85，適用 5-29-30-31-32）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 85 | J-2428（總成 J-2429） | Escapement cover (90 character) | 未印 | 84 | 字模庫下端，蓋住擒縱爪的全寬蓋板 | 大 | 不明（字模庫外面，可能外露） | 漏 |
| 85 | I-4909、I-2491–I-2494 | Matrix locking strip；stud、detent、guide | 未印 | 84 | 擒縱蓋內面 | 大 | 否 | 漏 |
| 85 | I-2495 | Matrix locking strip latch | 未印 | 84 | 擒縱蓋端部 | 中 | 不明 | 漏 |
| 85 | I-2291、I-2292 | Matrix locking bar end piece r.h.、l.h. | 未印 | 84 | 鎖條 I-2293 兩端 | 中 | 不明 | 漏 |
| 83 | I-375、I-374、I-3254 | Locking bar detent；screw；pin | 未印 | 82 | 鎖條 | 小 | 不明 | 漏 |
| 83 | I-377 | Magazine pi guide | 未印 | 82 | 字模庫邊緣 | 中 | 不明 | 漏 |
| 83 | I-576、I-7400 | Magazine name plate；holder | 未印 | 82 | 字模庫端面 | 中 | 是（名牌） | 漏 |
| 83 | I-357 | Font card holder clip | 未印 | 82 | 字模庫端面 | 中 | 是（字體卡夾） | 漏 |

小五金：D-4455／I-7977 8-32×1/2"、I-403 8-32×5/16"、I-407 10-32×1 1/4"、I-444 3/16"×1 1/4"、I-445 3/16"×1/2"、I-7978 8-32×3/8"、I-7979 8-32×3/4"、I-7980 10-32×1 7/32"、E-1020、G-142、I-1991、I-1989、I-1981、I-2176、D-1867。

### 1.8 庫框（p.93、95、97）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 93 | I-5852（I-5878、I-5879、I-5854、I-5856–I-5860） | Magazine frame matrix guard, assembled；upper、lower section；hinge、pin、spring | 未印 | 92 | 庫框上，上下兩片鉸接、帶彈簧的板 | 大 | 不明 | 漏：`MG_MatrixGuard` 掛這個料號，但它的名稱與裝法是下一列的 I-5421 |
| 109 | I-5421 | Automatic matrix guard | 未印 | 108 | 鎖在護板支座 I-5419／I-5420；EP31 步驟 141，Fig. 9 的 11 號鎖到支座 7、1 | 大 | 是（EP31 Fig. 9） | 疑似已做：`MG_MatrixGuard`（料號掛錯） |
| 93 | I-447、I-7959 | Magazine scale (90 character) | 未印 | 92 | 庫框前緣的槽號標尺，全寬 | 大 | 不明（標尺，應可見） | 漏 |
| 93 | I-3624、D-905 | Upper locking latch bracket；spring | 未印 | 92 | 字模庫鎖扣 I-3621 旁 | 中 | 不明 | 漏 |
| 97 | I-1028 | Frame, lower, r.h., stop stud | 未印 | 僅 OCR | 最下層庫框 | 小 | 不明 | 漏（已記） |
| 97 | I-3198、I-3231 | Lifting bar hinge pin；elevating piece spring | 未印 | 僅 OCR | 抬升條 | 小 | 否 | 漏（已記，`docs/modules/02.md`） |

小五金：F-6155、I-4033 1/4-24×1/4"、I-8050、E-145 14-24×1/2"、F-689 1/4-24×3/4"、I-5842 1/4-24×9/16"。
p.95 沒有新的漏件（I-5874、I-5876 是左件；I-7860 只在圖版，機型讀不到）。

### 1.9 庫框分離與承接臂（p.103，適用 5-31-32）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 103 | I-5914、I-5913、I-5915 | Supporting arm, l.h., connecting link；stud；screw | 未印；p.100 圖註螺孔 8×32 | 100、102 | 左承接臂 I-5904 旁，彎臂末端有長槽 | 大 | 不明 | 漏（已記，`docs/segment2c.md` 第 8 節裁定不做） |
| 103 | I-5918、I-5917、I-5923 | Connecting link latch；stop pin；screw | 未印 | 100、102 | 掛在 I-5914 上的閂 | 大 | 不明 | 漏 |
| 103 | I-6010–I-6014 | Supporting arm, l.h., safety latch；stud、stop、finger、screw | 未印 | 100、102 | 左承接臂的安全閂 | 中 | 不明 | 漏（已記，同上） |
| 103 | I-5911 | Supporting arm, l.h., stop | 未印 | 100、102 | 左承接臂 | 中 | 不明 | 漏 |
| 103 | I-5921、I-5978 | Lifting bar cam shaft operating lever, r.h.；l.h. spring | 未印 | 102 | 抬升凸輪軸右端的短把手；左端扭簧 | 中 | 不明 | 漏 |

小五金：I-416 1/4"×2"、F-3880 3/16"×1 3/8"、D-3042 10-32×7/16"、F-860 1/4-24×5/16"、F-2625 1/4-24×1/4"、I-5977、I-5414、E-484、E-1466、E-503、I-5906、G-939、I-2695、D-336、D-3615。
I-5406、I-5409、I-5904、I-5910、I-5937、I-5938 是已做物件的另一側。

### 1.10 護板桿、定位桿、定位塊（p.105、109、111、115）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 105 | I-7999（或 I-5826）、I-8003（或 I-5827） | Automatic matrix guard lever r.h.、l.h. | 未印 | 104 | 護板與定位桿軸 | 大 | 是（EP31 Fig. 7 的 8、3 號） | 疑似已做：`MG_GuardLever`（圖上右件是多段彎折、末端扁平的長桿，外形要再比對） |
| 109 | I-5419、I-5420 | Automatic matrix guard support r.h.、l.h. | 未印 | 108 | 導引托架兩端，沿長槽上下滑 | 大 | 是（EP31 Fig. 9 的 1、7 號） | 疑似已做：`MG_GuardSupport`（料號原本查不到，可補） |
| 111 | I-5398、I-5399、I-5402 | Locating block lever r.h.、l.h.；stop screw | 未印 | 110 | 護板與定位桿軸 I-5828，頂住定位塊 | 大 | 不明 | 漏（已記，`docs/segment2c.md` 裁定要做） |
| 115 | I-5366、I-5370、I-5390 | Locating block connecting bar r.h.、l.h.；gib | 未印 | 114 | 庫框兩側的 U 形大鈑 | 大 | 不明 | 漏（已記，同上） |
| 115 | I-5832、I-5833 | Locating block r.h.、l.h., upper | 未印 | 114 | 四個台階的定位塊，每側一件 | 大 | 不明 | 漏（已記，同上） |
| 115 | I-5834、I-6116 | Locating block, lower, r.h.、l.h. | 未印 | 114 | 同上，下段 | 大 | 不明 | 漏（已記，同上） |
| 115、155 | I-5841、I-2539 | Locating block (lower) adjusting piece | 未印 | 114、154 | 定位塊下，楔形帶長槽 | 中 | 不明 | 漏（已記，同上） |
| 115 | I-5871、I-5907、I-5041、I-5042 | Locating block guide, lower、upper；bracket | 未印 | 114 | 定位塊導桿 | 中 | 不明 | 漏（已記，同上） |
| 115 | I-5961 | Locating block support spring | 未印 | 114 | 定位塊與庫框之間 | 中 | 不明 | 漏（已記，同上） |
| 115 | I-807、I-1516 | Locating block screw roll；screw | 未印 | 114 | 定位塊 | 小 | 否 | 漏 |

小五金：C-150 1/4-24×23/32"、F-2771 1/4-24×11/16"、I-2031 10-32×1/2"、I-5872、I-5908、J-5182、D-354、H-140、I-5422、I-5206 1/4-24×15/16"、I-275。
p.111 的 I-5205、I-5206（support lever auxiliary）機型印 29 與 30，不適用 31。

### 1.11 庫框導向與調整（p.117）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 117、155 | I-5837、I-5838 | Frame, lower, guide rail r.h.、l.h. | 未印 | 116、154 | 最下層庫框左右的長直板 | 大 | 不明 | 漏（`MG_FrameGuide` 是 I-5892，不同件） |
| 117、155 | I-5839、I-5840 | Guide rail spacer r.h.、l.h. | 未印（配螺絲 I-5843 1/4-24×1"） | 116、154 | 導軌與座之間 | 中 | 否 | 漏 |
| 117、155 | I-6073 | Magazine frame side adjusting block | 未印 | 116、154 | 前導片座托架，兩支螺絲調左右 | 中 | 不明 | 漏 |
| 117 | I-5924、I-5933、I-5927、I-5928 | Guide side supporting roll bracket r.h.、l.h.；roll；stud | 未印 | 116 | 庫框側面的導滾輪座 | 大 | 不明 | 漏 |
| 117 | I-5353（或 I-6228）、I-5934、I-5930 | Guide ball bearing roll／guide roller；stud；lock screw | 柱 A＝1 7/16" | 116 | 庫框側面導滾輪 | 中 | 不明 | 漏 |

p.117 的 I-7343–I-7346（locating block 一組）回影像核對只標 5 型，I-5584、I-5585、I-3793、I-8005、I-1120 只標 29·30，都不列。

小五金：D-164 1/4-24×15/16"、F-689 1/4-24×3/4"、I-1873 5/16-18×1 3/8"、I-2536 5/16-18×1 1/8"、I-5583、I-5909、I-1072 1/4"×3/4"、I-4495 5/16-32×1/2"、I-4784 5/16-18×7/16"、I-5925 5/16-18×9/16"、I-5926 5/16-18×13/16"、I-5385 1/4-32×9/16"、E-947。

### 1.12 庫框升降（p.121–133）

31 型的組立圖是 p.118 下圖（I-4918，機號 57100 起 I-7807，圖註 Models 29 & 31）。

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 121 | I-5145–I-5148 | Crank detent housing；detent；spring；bushing | 未印 | 118 組立圖 | 手搖柄轂內的定位銷 | 中 | 否 | 漏 |
| 121 | F-5436、I-4437、I-4914 | Crank shaft ball bearing；retainer；spacer sleeve | 未印 | 118 組立圖、124 | 搖柄軸兩端 | 中 | 否 | 漏 |
| 125 | I-4920、I-8002 | Connecting shaft, upper；lower | 4"；A＝8 17/32" | 124 | 搖柄軸到蝸桿之間，分兩段的版本 | 大 | 不明 | 疑似已做：`MG_CrankShaftLower`（I-5847，A＝15 13/16"，一段的版本） |
| 125 | I-4921、I-4922、I-4923 | Connecting shaft coupling；locking；locking nut | 未印 | 124 | 兩段連接軸之間，端面有齒，外套螺帽；EP31 步驟 98 用它調搖柄角度（Fig. 6 的 11 號） | 中 | 是（EP31 Fig. 6） | 漏（會轉；EP31 有聯軸器，表示 31 型是兩段軸，模型用一段軸，版本不符） |
| 127 | I-6661、I-6662 | Elevating shaft guard r.h.、l.h. | 未印；螺絲 D-1401 8-32×9/16" | 126 | 升降滑柱周圍 | 中 | 不明 | 漏 |
| 127 | I-8073、I-8074 | Elevating shaft support；nut | 未印 | 126 | 滑柱托架 | 中 | 不明 | 漏 |
| 127 | I-8077 | Bracket cover side cap, assembled | 未印 | 126 | 蓋住 I-8068 側面橢圓孔的蓋 | 大 | 不明（托架罩外側） | 漏（已記，`MG_BracketCover` 備註） |
| 127 | I-5634 | Bracket end cap, assembled | 未印 | 126 | 滑柱托架端 | 中 | 不明 | 漏（同頁另有護罩端蓋 I-8072 `MG_BracketEndCap`，兩件並列、機型相同，是不同零件） |
| 127 | I-5819 | Elevating shaft shim | 未印 | 126、128 | 滑柱與齒條之間 | 大 | 否 | 漏 |
| 127 | I-2233 | Universal joint | 未印 | 126 | 連接軸 | 中 | 不明 | 疑似已做：`MG_UniversalJoint` |
| 129 | I-5262 | Balance spring drum instruction plate | 未印；字樣 [原文]「TURN DRUMS」 | 128 | 平衡彈簧筒旁 | 中 | 是（說明牌） | 漏 |
| 129 | I-5530 | Elevating shaft stop | 未印；螺絲 D-235 3/8-16×5/8" | 128 | 滑柱 | 中 | 否 | 漏 |
| 129 | I-6068 | Bracket setting screw bracket | 未印 | 128 | 滑柱托架 | 中 | 不明 | 漏 |
| 129 | I-3397、I-4927、I-4997、I-5762 | Spring drum detent pin knob、bracket、spring、pin | 未印 | 128 | 平衡彈簧筒定位 | 中 | 不明 | 疑似已做：`MG_DrumLock`（一件） |
| 131 | I-4980–I-4987、I-4943、I-4971 | Anti-friction roll；race；pin（側、上、下） | 未印 | 130 | 滑柱與托架之間 | 中 | 否 | 漏 |
| 131 | I-5001、I-5260 | Anti-friction roll dust cover, long、short | 未印 | 130 | 托架外面，蓋滾子孔 | 中 | 不明（托架外側，可能外露） | 漏 |
| 131 | I-7989、I-8006、I-7994 | Stop pawl link；upper end；adjusting stud | 未印 | 130 | 停止掣子拉桿 | 大 | 不明 | 疑似已做：`MG_PawlRod`、`MG_PawlRodEnd`（可能是另一段，要再核對） |
| 131 | I-5003–I-5006、E-935 | Stop pawl lever rod；shoe、sleeve、nut、spring | 未印 | 130 | 停止掣子拉桿（較早版本） | 大 | 不明 | 疑似已做：`MG_PawlRod`（I-6715 版） |
| 133 | I-4964、I-4965、I-4966 | Worm bearing cover, front；packing；washer | 未印 | 132 | 蝸桿箱前端 | 中 | 不明 | 漏（已記，`MG_WormBearing` 備註） |
| 133 | I-4933、I-4945、I-4952、I-4960、I-4937–I-4939 | Ball bearing；roller race、sleeve；lock washer、nut | 未印 | 132 | 彈簧筒軸 | 中 | 否 | 漏 |
| 133 | I-4974 | Worm gear bushing | 未印 | 132 | 蝸輪轂，大圓盤 | 中 | 否 | 漏 |

小五金：E-69／I-4924 1/4"×15/16"、D-86 8-32×9/32"、A-324 3/8"×2 1/8"、C-142 3/8-16×3/4"、E-738 5/16-18×7/8"、E-224、I-1072 1/4"×3/4"、I-5208 1/4-24×1/2"、I-4934、I-4954、I-4956、I-4993、I-4994、D-4877、I-5868。
p.127 的孔蓋 A-833、A-885 只標 5 型，不列。p.125 的 I-5060、I-5098、I-5099、I-5191 等機型不含 31，不列。

### 1.13 固定前導片座（p.155，適用 5-31-32）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 155 | J-3078 | Stationary front guide holder | 未印 | 154 | 橫在左右前導片座托架 J-5523、J-5522 之間；圖上是上下緣各一排導片的弧形長罩，兩端有耳 | 大 | 是（EP31 Fig. 12 的 9 號，`docs/segment2b.md`） | 漏：兩側托架都有，中間這件沒有 |
| 155 | J-3625 | Assembling guide, upper, locking rod | 未印 | 154 | 穿過 J-3078 上緣的導片 | 大 | 不明 | 漏 |
| 155 | I-1697 | Holder bracket, r.h., support | 未印 | 154 | 右托架 J-5522 下方，鎖分類器托架 | 大 | 不明 | 漏（EP5 步驟 25 有它的螺絲） |
| 155 | J-5512、J-5525 | Holder bracket, l.h., adjusting screw；nut | 1/2-12×3 9/16"；1/2-12×1" | 154 | 左托架 | 大 | 不明 | 漏 |

小五金：A-555 3/8-16、A-730 5/16"×7/8"、A-731 5/16"×1 1/4"、A-732 1/4"×3/4"、D-407 3/8-16×3/4"、F-861 5/16"×1 3/4"、I-1072 1/4"×3/4"。

### 1.14 組字入口、面板、間隔楔盒、組字器（p.203–235）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 203 | D-3317、D-3316、D-3328 | Assembler entrance plate guide；extension；extension, short | 未印 | 202 | 組字入口下板斜邊的長導條 | 大 | 不明（下板前面，可能外露） | 漏 |
| 203 | D-2678、D-2735 | Plate guide adjusting bracket；bracket | 未印 | 202 | 上面導條的托座 | 小 | 不明 | 漏 |
| 205 | D-1747 | Entrance cover latch spring | 未印 | 僅 OCR | 入口蓋鎖扣 `AS_LatchBracket` | 小 | 不明 | 漏 |
| 205 | J-115 | Matrix delivery belt supporting plate bracket | 未印 | 僅 OCR | 輸送帶托板 | 中 | 不明 | 漏 |
| 205 | D-5453、D-5455 | Delivery belt tension pulley arm；spring | 未印 | 僅 OCR | 輸送帶張力輪 | 中 | 不明 | 疑似已做：`AS_TensionBracket`（擺臂併入，彈簧未做） |
| 205 | D-3319 | Assembler chute finger spring | 未印 | 僅 OCR | 組字滑槽手指 | 小 | 不明 | 漏（已記，`docs/modules/03.md`） |
| 225 | D-5898 | Spaceband chute hinge plate and handle, assembled | 未印 | 僅 OCR | 間隔楔滑槽 | 中 | 不明 | 疑似已做：間隔楔滑槽一組（要再核對把手） |
| 227 | D-180 等 | Spaceband box pawl lever hinge pin | 未印 | 僅 OCR | 間隔楔盒 | 小 | 否 | 疑似已做：`AS_SBPawlShaft` |
| 231 | D-5102 | Assembler cover retaining lever guide | 未印 | 僅 OCR | 組字器護板扣桿 `AS_CoverLever` 旁 | 小 | 不明 | 漏 |
| 233 | D-3014、D-3015、D-5770 | Star pinion friction nut；disk；disk, back | 未印 | 232 | 星輪摩擦離合 | 小 | 否 | 漏 |
| 233 | D-5763、D-6494、D-6493、D-6595 | Friction stud；spring retainer；nut；screw | 未印 | 232 | 同上（後期版） | 小 | 否 | 漏 |

小五金：E-1024 1/4-24×3/4"、D-6194 6-48×5/8"、H-3224、I-845、BB-99 8-32×3/8"、D-1070 1/4"×1 15/16"、D-235 3/8-16×5/8"、D-5590 8-32×1/2"、D-1765 10-32×3/4"、G-1783 8-32×1/2"、F-1266 1/4-32×13/32"、D-5507 5-40×5/16"。
p.207 是導片料號對照表，`AS_Guide` 已涵蓋。p.209 沒有新的漏件。p.203 的 D-4885、p.209 的 D-4788 機型印 29 與 30，不列。

## 二、C51-2（印刷頁 236–276；含接續的 234–235）

31 型用 30 em 件；圖版標 42 EM 的（例如 D-6530、B-846）不列。p.277–335 已另有人盤點，略過。

### 2.1 組字滑座與煞車（p.235、237、239，適用 5-29-30-31-32）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 237 | D-4431 | Assembler slide return spring | 未印 | 236 | 滑座回位發條，在鼓 `AS_ReturnDrum` 內 | 中 | 否（筒內） | 漏（已記，`docs/modules/03.md`） |
| 237 | D-4427–D-4429、D-983、D-4432 | Return spring stud bearing；post；stud；spring；lock plate | 未印 | 236 | 發條筒的軸與鎖片 | 中 | 否（筒內） | 漏 |
| 235 | D-3074 | Assembler slide anti-friction roll stud | 未印 | 僅 OCR | 滑座滾輪 `AS_SlideRoll` | 小 | 否 | 漏 |
| 237 | D-4502 | Assembler slide release extension hinge stud | 未印 | 236 | 煞車手動釋放桿 `AS_ReleaseFinger` | 小 | 不明 | 漏 |
| 235 | D-1152、D-1227 | Slide bracket pawl spring；slide clamp spring | 未印 | 僅 OCR | 擋桿 `AS_SlidePawl`、夾塊 `AS_SlideClamp` | 小 | 不明 | 漏（已記，零件表備註） |
| 235 | D-1462 | Assembler slide brake operating lever spring | 未印 | 僅 OCR | 煞車操作長桿 `AS_BrakeLever` | 小 | 不明 | 漏 |
| 235–239 | D-3250、D-5441 | 間隔楔緩衝指的其他版本 | 未印 | 236、238 | 組字滑座 | 中 | 不明 | 疑似已做：`AS_BandBuffer`（D-6389） |

### 2.2 組字升降架（p.243–251，適用 5-29-30-31-32）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 243 | D-4413 | Assembling elevator shield | 未印；螺絲 E-119 6-48×1/4" | 242 | 組字升降架正面的護板 | 大 | 是（主控在照片上看到） | 漏（這次盤點的起因） |
| 245 | D-1453 | Assembling elevator scale (30 em) | 未印 | 244 | 升降架前面，全長 em 標尺 | 大 | 是（標尺） | 漏 |
| 247 | D-670、D-5597 | Em scale sliding pointer；spacer | 未印 | 246 | 在標尺上滑動的指針 | 中 | 是（標尺旁） | 漏（可動） |
| 245 | D-6529 | Gate em scale strip | 未印 | 244 | 閘門 `AS_ElevGate` 上的刻度條 | 大 | 不明 | 漏 |
| 245 | D-3287 | Assembling elevator gate handle | 未印 | 244 | 閘門的把手 | 中 | 是（把手） | 漏 |
| 245 | D-5143（大星輪用 D-5129）、D-5131 | Assembling elevator gate pawl；spring | 未印 | 244 | 閘門右端，擋住字模的 pawl | 小 | 不明 | 漏（會動；`AS_ElevPawl` D-5142 是後軌那一件） |
| 245 | D-2731 | Assembling elevator gate matrix fender | 未印 | 244 | 閘門 | 中 | 不明 | 漏 |
| 245 | D-6068、D-6083 | Assembling elevator gate operating cam | 未印 | 244 | 推開閘門的凸輪片 | 中 | 不明 | 漏（會動） |
| 243 | D-4211、D-4212 | Matrix support rail cam；pin | 未印 | 242 | 字模支軌 | 中 | 不明 | 漏 |
| 247 | D-3663、D-3664、D-3665 | Matrix support rail (30 em)；spring；spring block | 未印 | 246 | 升降架內，全長 | 大 | 否 | 漏 |
| 247 | D-6062（或 D-6584） | Assembling elevator matrix retaining rail | 未印 | 246 | 升降架內，全長 | 大 | 不明 | 漏 |
| 247 | D-74 | Assembling elevator latch spring | 未印 | 246 | 鎖扣 `AS_ElevLatch` | 中 | 不明 | 漏 |
| 243–247 | D-80 | Back rail pawl spring | 未印 | 242、246 | 後軌 pawl `AS_ElevPawl` | 小 | 否 | 漏 |
| 249 | D-2210 | Duplex rail, long, lever rod (30 em) | 未印 | 248 | 長軌操作桿 D-573（併在 `AS_RailLever`）的連桿 | 大 | 不明 | 漏（會動） |
| 249 | D-1361 | Duplex rail cap (30 em) | 未印 | 248 | 蓋住長、短軌的長條 | 大 | 不明 | 漏 |
| 249 | D-1049 | Duplex rail, long, finger | 未印 | 248 | 長軌端的手指 | 中 | 不明 | 漏 |
| 249 | D-568、D-2317 | Duplex rail guide plate；spring | 未印 | 248 | 軌座 | 小 | 否 | 漏 |
| 249 | D-100、D-5558 | Matrix detaining plate, back、front | 未印 | 248 | 升降架右端入口，前後各一 | 小 | 否 | 漏 |
| 249 | D-3666、D-3668 | Matrix buffer, lower、upper section, back (30 em) | 未印 | 248 | 後側緩衝塊，上下兩段 | 中 | 否 | 疑似已做：`AS_BufferBack`（D-3345，一塊） |

小五金：E-119 6-48×1/4"、D-5124 3/8-16×15/32"、D-923、D-924、D-97、D-3230。

### 2.3 傳送滑座與輔助行安全桿（p.252–261，適用 5-29-30-31-32）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 253 | D-5488 | Long finger block locking rack | 未印 | 僅 OCR | 滑座橫桿 `DL_SlideBar` 上的齒條 | 大 | 不明 | 漏 |
| 255 | D-5491、D-5492、D-5489、D-5490 | Long finger block locking pawl；stud、spring、spacer | 未印 | 254 | 長指座 `DL_LongFingerBlock` | 中 | 不明 | 漏（會動） |
| 255 | D-5500 | Locking pawl operating cam | 未印 | 254 | 面板左端，放開上面的 pawl | 中 | 不明；`16_face_plate_left_end.md` 說最像照片裡的那片斜條，但不能認定 | 漏 |
| 255 | D-1063、D-1064、D-1065、D-3821 | Long finger friction 一組 | 未印 | 254 | 長指座內 | 小 | 否 | 漏 |
| 255 | D-3814 | Long finger matrix retaining spring | 未印 | 254 | 長手指 | 中 | 不明 | 漏 |
| 255 | D-3261 | Matrix straightening spring | 未印 | 254 | 長手指 | 中 | 不明 | 漏 |
| 255 | D-3266、D-3267 | Long finger spring | 未印 | 254 | 長手指上下段 | 小 | 否 | 漏 |
| 249、C52 p.7 | D-5126 | Auxiliary line safety lever cam | 未印 | 248 | 配輔助行安全桿 `DL_AuxSafetyLever` | 中 | 不明 | 漏 |
| 253–255 | D-1221；D-1224、D-1435 | Slide head；long finger clamp（其他版本） | 未印 | 254 | 傳送滑座 | 中 | 不明 | 疑似已做：`DL_SlideHead`、`DL_SlideClamp` |
| 259 | B-920 | Delivery lever bushing (30 em) | 未印 | 258 | 傳送長桿頂端 | 小 | 否 | 漏（已記，`docs/modules/04.md`） |

小五金：D-206 等銷與螺絲。
輔助行安全桿 D-2915 一組（D-2916、D-2918、D-2944、D-2945）在盤點途中已補進零件表（`DL_AuxSafetyLever` 等），不列。

### 2.4 升降移轉與間隔楔桿（p.262–275，適用 5-29-30-31-32）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 269 | D-3333、D-3219、D-3220 | Intermediate channel matrix vertical aligning piece；spring；gib | 未印 | 268 | 中間通道，把字模扶正的彈壓塊 | 小 | 不明 | 漏（會動） |
| 263 | D-2327 | Intermediate bar facing | 未印 | 僅 OCR | 中間橫樑 | 中 | 不明 | 漏 |
| 267 | B-787（或 B-859）、B-244、B-101 | Spaceband lever pawl guide (30 em)；guide piece；bushing | 未印 | 僅 OCR | 間隔楔 pawl `RE_SpacebandPawl` 下方的導件 | 中 | 不明 | 漏 |
| 265 | B-910（或 B-530） | Spaceband lever operating handle (30 em) | 未印 | 僅 OCR | 間隔楔長桿的手柄 | 中 | 是（手柄；位置待照片確認） | 漏 |
| 271 | D-3053、D-3055–D-3057、D-3063、D-3080 | 燈座零件（托架 D-3061 已在零件表） | 未印 | 270 | 燈座 | 中 | 是（EP31 照片可見燈） | 疑似已做：`RE_LightHolder`（座與托架簡化為一件） |

小五金：B-858 .526×2"、E-168。p.273–276 沒有新的漏件。

---

## 三、C52（標題或列內機型含 31 的頁）

C52 多數頁印「適用所有機型」（`[轉述]` 頁尾註明除非另標），因此計入 31 型。

### 3.1 第一升降夾板與滑座（p.1–7、17）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 3 | E-374、E-384、E-390 | First elevator jaw duplex rail cap (30 em)；lever plate | 未印 | 2 | 前後夾板內側的長條 | 大 | 否 | 漏 |
| 3 | E-993、E-991 | First elevator slide safety stop plate, assembled；stud | 未印 | 2 | 滑座 `DL_FESlide` | 中 | 不明 | 漏 |
| 3 | E-355、E-1262、E-378 | Jaw spring pawl, back、front (30 em)；keeper | 未印 | 2 | 夾板左端，防字模退出 | 中 | 不明 | 漏（會動） |
| 3 | E-4392 | First elevator jaw duplex rail banking plate | 未印 | 2 | duplex rail 端部 | 小 | 否 | 漏 |
| 3 | E-3835、E-3834 | Line stop friction spring；retaining pin | 未印 | 2 | 夾板內的行止塊 | 小 | 否 | 漏 |
| 5 | E-1353 | First elevator slide recasting block | 未印 | 僅 OCR | 第一升降滑座 | 中 | 不明 | 漏 |
| 7、17 | E-1854 | First elevator jaw, back, guard, assembled (30 em) | 未印 | 6、16 | 後夾板外側的長護板 | 大 | 不明（護板） | 漏 |

### 3.2 夾口架與行長調整（p.8–17）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 11 | E-487 | Vise cap facing | 未印 | 10 | 夾口蓋的耐磨片 | 中 | 不明 | 漏 |
| 11 | E-1288、C-148、E-4319 | Vise locking screw spring plunger；spring；safety pin | 銷 3/16"×1" | 10 | 夾口鎖緊螺絲內 | 小 | 否 | 漏（已記，`docs/modules/05.md`） |
| 11 | E-2320、E-2064 | Mold slide spring buffer plunger；spring | 未印 | 10 | 夾口架，頂住模滑座 | 中 | 否 | 漏（會動） |
| 11、17 | E-1664、E-1665、I-287 | Vise jaw, l.h., detent pin；plate；spring | 1/8"×.625 | 10、16 | 左夾口 | 小 | 不明 | 漏 |
| 15 | E-4669（或 E-1890）、E-1891 | Vise jaw, l.h., adjusting rod locking block；plate | 未印 | 14 | 行長調整桿的鎖定塊 | 中 | 不明 | 漏（會動） |
| 15 | E-1889、E-1892、E-1893 | Wedge block spring；keeper；spring | 彈簧 3/16"×13/32" | 14 | 左夾口楔塊 | 小 | 否 | 漏 |
| 15 | E-1896 | Vise jaw, l.h., adjusting bar handle | 未印 | 14 | 行長調整桿的手柄 | 小 | 是（操作手柄） | 漏 |
| 15 | E-1899、E-1900 | Vise jaw, l.h., em scale pointer；support | 未印 | 14 | 行長刻度的指針 | 小 | 是（刻度旁） | 漏 |
| 15 | E-2021 | Adjusting rod locking pin detent | 未印 | 14 | 行長調整桿 | 小 | 否 | 漏 |
| 15 | C-349 | Vise jaw, l.h., wedge wiper | 未印 | 14 | 左夾口楔 | 小 | 否 | 漏（已記，`docs/modules/05.md`） |
| 15 | E-584、E-591 | Vise jaw, l.h., wedge guide | 未印 | 14 | 左夾口楔 | 小 | 否 | 漏 |
| 17 | E-3831、E-4828 | Vise jaw, r.h., block supporting plate (30 em) | A＝1 15/16"；A＝2 27/32" | 16 | 右夾口 | 中 | 不明 | 漏 |
| 17 | E-1239 | Vise jaw, r.h., banking, assembled | 未印 | 16 | 右夾口 | 中 | 不明 | 漏 |

小五金：E-2025 3/64"×15/16"、E-4365、G-126 1/4-24×7/8"、E-77、E-1878、B-26。p.15A–15B 的新式 wedge bushing（E-4471–E-4511）是替代版，見第四節。

### 3.3 模盤傳動、模滑座（p.25–31）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 25 | A-1012（總成 A-1025） | Mold turning gear cover | 未印 | 24 | 模盤傳動齒輪的罩 | 大 | 不明（外罩，應可見） | 漏 |
| 25 | C-349、C-350、C-2007 | Mold turning cam shoe wiper；bracket；wire | 未印 | 24 | 凸輪 3 旁，擦凸輪片的油氈 | 中 | 不明 | 漏 |
| 25 | F-642、F-3327、F-2245 | Mold disk pinion spring；driving pin；bushing | 未印 | 24 | 小齒輪 `CA_DiskPinion` 內 | 中 | 否 | 漏 |
| 27 | F-1620、F-2920 | Mold disk slide facing (30 em)；stud plug | 未印 | 僅 OCR | 模滑座前面 | 中 | 不明 | 漏 |
| 29 | F-7570、F-7573 | Mold disk slide safety stop link bracket；link (30 em) | 未印 | 28 | EP31：連桿與托架裝在模盤上導件和 mold gear arm 之間 | 大 | 是（EP31 Fig. 13 的 4、5 號） | 漏（已記，`docs/modules/05.md`） |
| 29 | F-6661、F-6673 | Mold disk guide, lower, lubricator, assembled | 未印 | 28 | 模盤下導件 `CA_DiskGuideLower` | 中 | 不明 | 漏 |
| 31 | E-327、E-2058–E-2061 | Mold disk locking stud block, r.h., wiper 一組 | 未印 | 30 | 右鎖柱座的擦油片 | 小 | 否 | 漏 |
| 31 | E-996、E-997、E-998 | Mold disk locking stud block, l.h. | 未印 | 30 | 夾口架左側 | 中 | 不明 | 疑似已做：`CA_StudBlockL`（E-995） |
| 31 | A-827、I-576 | Name plate holder clip；mold name plate | 未印 | 30 | 模盤外面的鑄模名牌 | 中 | 是（名牌） | 漏 |

小五金：F-214 5/16"×2 3/8"、F-215 1/4"×1 3/4"、G-3092、F-643。
水冷管件 F-1232、F-1233、F-1236、F-1477（5 7/8" long）、F-1478（9 1/4" long）、F-1479、F-1621、F-1696：`docs/known_issues_notes.md` 已寫明冷卻水管屬選配不做，不計。

### 3.4 鑄模凸輪桿與鑄模擦拭（p.47–49、127）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 47 | BB-705、BB-684、BB-681、BB-682、BB-706、BB-725、BB-726 | Mold safety slide control lever (30 em)；link 等 | 未印 | 46 | 鑄模凸輪桿左側的耳 | 大 | 不明 | 漏（已記，`docs/modules/06.md`） |
| 127 | BB-686、BB-687、BB-688、BB-690、BB-697、BB-698、BB-710 | Automatic stopping lever, upper, mold safety bracket；slide；stop | 未印 | 126 | 自動停止上桿旁的安全滑片 | 中 | 不明 | 漏（已記，同上） |
| 47 | BB-147、BB-153、BB-154 | Mold cam lever 定位銷彈簧等 | 未印 | 46 | 鑄模凸輪桿手柄 | 小 | 否 | 漏（已記，同上） |
| 47 | BB-262、BB-261 | Mold cam roll eccentric pin handle；washer | 未印 | 46 | 偏心銷 `CA_MoldCamRollPin` 的調整手柄 | 中 | 不明 | 漏 |
| 49 | F-883、F-884–F-886（總成 F-898） | Mold wiper lever (30 em)；wiper、keeper、spring | 未印 | 48 | 模盤前面的擦拭桿 | 大 | 不明 | 漏（會動；`TR_MoldWiper` 只有一片毛氈） |
| 49 | F-4602、F-4600、F-4601、F-4266（總成 F-4603） | Mold wiper, back, bracket (30 em)；holder；圓形毛氈；spring | 未印 | 48 | 模盤後面；EP31 步驟 68 鎖在左前立柱的凸台 | 大 | 是（EP31 Fig. 2 的 29 號） | 漏（同上；`TR_MoldWiper` 沒有料號，是前或後要再認） |

小五金：BB-148 8-32×5/16"、BB-709 1/4-24×19/32"、BB-712 10-32×21/32"。

### 3.5 推出機構（p.53–59）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 53 | F-2325 | Ejector blade guide (30 em) | 未印 | 52 | 模滑座右壁 | 大 | 不明 | 疑似已做：`TR_BladeGuide`（F-2328） |
| 53 | F-1962 | Ejector blade link stop (30 em) | 未印 | 52 | 推出片連接片 `TR_BladeLink` | 中 | 不明 | 漏 |
| 53 | F-1468、F-2326、F-2327 | Ejector slide keeper；buffer | 未印 | 52 | 推出滑座 | 中 | 不明 | 漏 |
| 55 | F-1503（或 F-6777）、F-1502、F-1310、F-1311 | Ejector blade scale bar (30 em)；scale、connection、plate | 未印 | 54 | EP31 步驟 136：插進傳送通道板的槽，接推出片選擇桿 | 大 | 是（EP31 Fig. 5 的 7 號） | 漏（已記，`docs/modules/07.md`；該文件說裝配位置看不清楚，這個步驟有寫） |
| 55 | F-4680、F-4681、F-6873、E-327 | Controller lever latch handle；locking piece；spring | 未印 | 54 | 選擇手柄上的按把 | 中 | 是（手把） | 漏（已記，同上） |
| 55 | F-1306 | Ejector blade controller lever latch | 未印 | 54 | 選擇手柄的掣子 | 中 | 不明 | 漏（會動） |
| 59 | E-2107–E-2111；E-3864、E-3865 | Vise automatic stop rod guide；knife, back, waste metal chute | 未印 | 58（僅 OCR） | 出現在自動推出控制的頁 | 中 | 不明 | 漏（不確定是不是標準件） |

### 3.6 修刀（p.63–67）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 63 | E-1630、E-1631 | Knife, r.h., liner, lower；upper (30 em) | A＝2 25/32" | 62 | 右刀下的墊條 | 中 | 否 | 漏 |
| 63 | E-759 | Knife, l.h., adjusting spring | 未印 | 62 | 左刀 | 小 | 否 | 漏 |
| 63 | E-953 | Vise jaw, r.h., adjusting screw | 3/8-32×1 9/32"（p.73） | 62 | 夾口架右側 | 中 | 不明 | 漏 |
| 65 | E-2326、E-2338、E-2339 | Knife, r.h., slide bracket support；gib；screw | 未印 | 64 | 滑座架 `TR_KnifeSlideBracket` 下 | 中 | 不明 | 漏 |
| 65 | E-2327 | Knife, r.h., adjusting screw pointer | 未印 | 64 | 右刀調整螺絲 | 小 | 是（指針） | 漏 |
| 65 | E-2333、E-2337、E-4067、E-2331 | Sector locating pin；bushing；yoke | 未印 | 64 | 選擇輪定位 | 小 | 否 | 漏（已記，`docs/modules/07.md`） |
| 65 | E-2350、E-2352 | Slide pusher roll；cam | 未印 | 64 | 旋鈕內推凸輪 | 中 | 否 | 漏（已記，同上） |
| 65 | E-2347 | Slide pusher rod bearing | 未印 | 64 | 推桿 `TR_KnifePusherRod` 的軸承座 | 中 | 不明 | 漏 |
| 67 | E-4756、E-4003、D-3464、E-4871 | Knife wiper operating lever (30 em)；roll；collar | 未印 | 66 | 刀擦的操作臂 | 中 | 不明 | 疑似已做：`TR_WiperLever`（E-2143，另一版） |
| 67 | E-3661 | Knife wiper operating lever spring (30 em) | 未印 | 66 | 刀擦操作臂 | 中 | 不明 | 漏 |

### 3.7 收集盤與推鉛條桿（p.77–79）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 77 | E-1797 | Galley slug spring | 未印 | 76 | 收集盤 | 中 | 是（收集盤全部外露） | 漏 |
| 77 | E-859、E-2050 | Galley rail 鈕；右托架緩衝片 | 未印 | 76 | 收集盤 | 小 | 是（收集盤） | 漏（已記，零件表備註） |
| 79 | B-776、B-774 | Slug lever stop bracket (30 em)；adjusting screw | B-774 1/4-24×1 1/2" | 78 | 推鉛條桿的停止座 | 中 | 不明 | 漏（已記，`docs/modules/07.md`） |
| 79 | B-777、B-783 | Slug lever stop；stud | 未印 | 78 | 裝在 B-776 上 | 中 | 不明 | 漏（會動） |
| 79 | B-641、B-644、E-3361 | Slug lever slug buffer；spring；pin | 銷 3/32"×5/8" | 78 | 推鉛條桿前端 | 中 | 不明 | 漏（會動） |
| 79 | E-4307 | Slug lever stop, auxiliary (30 em) | 未印 | 78 | 推鉛條桿 | 中 | 不明 | 漏 |
| 79 | B-784、G-2891 | Torsion spring adjusting collar；screw | 未印 | 78 | 推鉛條桿扭簧 | 小 | 不明 | 漏 |

小五金：D-964 galley stop pin。

### 3.8 電鍋與溫控（p.83–97、125）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 83 | F-3640 | Pot, micro-therm, jacket cover | 未印 | 82 | 鍋蓋 | 大 | 是 | 疑似已做：`CA_PotCover`（料號原本查不到，文件已有討論） |
| 95 | F-8057、F-8070（總成 F-8203 A.C.） | Relay and switch box；cover | 未印 | 94 | 控制盒，盒面有指示燈與開關 | 大 | 是（控制盒） | 疑似已做：`CA_ControlBox`、`CA_ControlBoxDoor`（料號原本查不到，可補） |
| 83 | F-3642 | Jacket cover asbestos holding guard | 未印 | 82 | 鍋蓋下的框 | 大 | 不明 | 漏 |
| 83 | F-3049 | Pot, electric, splash guard (30 em) | 未印 | 82 | 鍋上方 | 大 | 不明 | 漏 |
| 83 | F-4155、F-6128 | Jacket plate；shim | 未印 | 82 | 鍋套 `CA_PotJacket` | 中 | 不明 | 漏 |
| 93 | F-7212、F-8012、F-8013 | Crucible bellows guard；bulb guard (30 em) | F-8012 A＝7/8" | 僅 OCR | 鍋內溫控感測件 | 中 | 否 | 漏 |
| 93 | F-8325 | Pot crucible guard | 未印 | 僅 OCR | 坩堝 | 中 | 不明 | 漏 |
| 87 | F-6945、F-6950、F-6963 等 | Throat heater clamp；heater end clamp；connecting wire (30 em) | 未印 | 僅 OCR | 鍋內 | 中 | 否 | 漏（內部電件，合列一列） |
| 95 | F-7933、F-8058 等 | 繼電器與接點 | 未印 | 94 | 控制盒內 | 中 | 否 | 漏（內部電件，合列一列） |

### 3.9 泵與泵桿停止（p.99–109）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 109 | BB-212、BB-213、BB-214 | Pot pump lever stop lever；fulcrum screw；spring | 未印 | 108 | 裝在托架 BB-215 上，伸到泵桿的 catch block 下 | 中 | 是（EP31 Fig. 2 的 16 號） | 漏（會動；和 p.106–107 的 safety stop lever `JU_PumpStop*` 是並存的兩組，EP31 步驟 50 與 51 分開裝） |
| 109 | BB-215 | Pot pump lever stop lever bracket (30 em) | 未印 | 108 | 上面這支桿的托架 | 大 | 不明 | 漏 |
| 109 | BB-598–BB-601、BB-218（總成 BB-602） | Stop lever operating lever (30 em)；adjusting screw；safety spring | BB-600 8-32×1 3/4"（p.155） | 108 | 由右夾口帶動停止桿的長桿，和 `JU_PumpStopLong` 一起套在鎖柱托架 | 大 | 是（EP31 Fig. 2 的 21 號） | 漏（會動） |
| 109 | BB-219 | Operating lever bracket (30 em) | 未印 | 108 | 上面長桿的托座 | 中 | 不明 | 漏 |
| 109 | BB-558（或 BB-520） | Stop lever catch block (30 em) | A＝17/32"；A＝5/8" | 108 | 停止桿頂住的硬塊；型錄註明 BB-558 配 BB-561，即 `JU_PumpStopLong`，所以 31 型用 BB-558 | 小 | 不明 | 漏（EP31：停止桿與它的間隙 1/64"） |
| 105 | BB-488、BB-490、BB-711、BB-104 | Pot pump locking pin (30 em)；chain | 未印 | 104（僅 OCR） | 柱塞桿的插銷與鏈條 | 中 | 是（鏈條插銷） | 漏（已記，`docs/known_issues_notes.md`） |
| 105 | F-4482 | Pot pump locking pin keeper | 未印 | 104（僅 OCR） | 插銷旁 | 小 | 不明 | 漏 |

小五金：BB-220 10-28×7/8"、G-126 1/4-24×7/8"、F-4050／F-4051 3/8-32×3/4"。

### 3.10 驅動與凸輪（p.127–153）

| 頁碼 | 料號 | 英文名稱 | 尺寸 | 單件照 | 裝在哪 | 大小 | 外露 | 狀態／疑似已做 |
|---|---|---|---|---|---|---|---|---|
| 137–141 | C-1278；C-149、C-1470；C-1554、C-1585／C-1700；C-1870 | Cam shoe：delivery；mold turning short、long；pot short、long；first elevator | 未印 | 140 | 鎖在各凸輪外緣的耐磨片 | 大 | 不明 | 疑似已做：外形併在凸輪 1、3、8、10 的物件裡；沒有獨立零件（只有泵的 `DR_PumpCamShoe` 是獨立件） |
| 141 | C-348 | Delivery and elevator transfer cam locating piece (30 em) | 未印 | 140 | 凸輪 10 | 中 | 不明 | 漏 |
| 143 | C-802 | Pump cam filling piece（Models 5, 31–34） | 未印 | 僅 OCR | 泵凸輪片旁 | 中 | 不明 | 漏 |
| 127–131 | C-591 | Intermediate shaft bushing | 未印 | 126 | 中間軸 | 中 | 否 | 疑似已做：`DR_InterBushing` |
| 147 | C-1434、C-1435 | Motor, geared, driving pulley gear guard, large、small | 未印 | 僅 OCR | 馬達齒輪罩 | 大 | 是 | 疑似已做：`DR_MotorGuard` |
| 147 | C-1408 | Motor, geared, driving pulley gear guard brace | 未印 | 僅 OCR | 齒輪護罩 `DR_MotorGuard` 的撐條 | 中 | 不明 | 漏 |
| 145 | F-7980、C-1132、C-1130、C-1131、C-1544 | Motor snap switch, single phase；condulet；cable connector；elbow | 未印 | 僅 OCR | 馬達開關與接線盒 | 中 | 不明 | 漏 |
| 145 | C-1513、C-1519 | Motor flexible steel armored cable, two wire, assembled | 43" long；55 3/4" long | 僅 OCR | 馬達到開關與電源的鎧裝電纜 | 大 | 不明（走線在機器外面，應可見） | 漏（零件表沒有任何電纜） |

**已裁定不裝**：主驅動皮帶惰輪組 C-1620–C-1624、B-508、C-556（C52 p.135，括號內機型含 31；影像已核對）。專案先前依加油表與照片裁定不裝，不計入漏件數。型錄這頁的機型欄與那個裁定的理由不一致，只呈報。

---

## 四、替代品、選購附件、工具、換字體用配件（不計入漏件）

| 出處 | 內容 | 不計理由 |
|---|---|---|
| C51-1 p.7 | J-2168、J-6266 稿架托板別版 | 替代 |
| C51-1 p.11 | H-3213–H-3219、H-2607、H-2610 thin／en／em space 操作桿；H-288–H-308、H-2291–H-2296 特殊鍵帽 | 選購 |
| C51-1 p.13 | H-566、H-3929、H-4780 其他材質滾筒；H-2897 | 替代；工具 |
| C51-1 p.83–87 | 3/4 長、短、universal 字模庫；linolite 庫入口全套；J-1080、J-2018 字模盤 | 替代；工具 |
| C51-1 p.93 | I-6070 庫框調整量規 | 工具 |
| C51-1 p.127、133 | I-8078 扳手、I-5043 發條插棒 | 工具 |
| C51-1 p.129 | I-6153（A＝2 3/4"）、I-6154（A＝5 1/4"）、I-6155（A＝7 3/4"） | 庫數較少時用；我們是 4 庫 |
| C51-1 p.231–233 | fast speed 皮帶輪組、大星輪、D-6598 可調星輪 | 替代 |
| C51-2 p.235 | D-4757 反向刻度 (30 em)、D-5677 指針 | 替代配置 |
| C51-2 p.251 | D-4363–D-4373 hand stick | 選購附件 |
| C52 p.7、9 | D-3398 (42-45 pt)、head-letter 填片各種厚度 | 換字體用 |
| C52 p.15A–15B | E-4471–E-4511 新式 wedge bushing | 替代版 |
| C52 p.35–37 | air cooled mold blower | 選購附件 |
| C52 p.43–45 | 各種鑄模、不同厚度 liner、六穴模盤 | 換字體用 |
| C52 p.50–61 部分 | automatic ejector control、其他寬度推出片 | 選購；換行寬用 |
| C52 p.65、73–75 | E-1773 扳手、新式修刀座 | 工具；替代版 |
| C52 p.77 | E-4308 輔助手指 | 選購附件 |
| C52 p.85、107、111–125 | 42 em 鍋、瓦斯鍋、BB-595／BB-670／BB-675 | 替代 |
| C52 p.151–153 | V-belt、jack shaft、變速皮帶輪、C-2043、C-2148 | 選購 |

---

## 五、核對範圍與限制

| 型錄 | 核對文字頁 | 零件列 | 適用 31 型 | 機型欄讀不清 |
|---|---|---|---|---|
| C51-1 | 39 | 2092 | 1417 | 80 |
| C51-2 | 20 | 927 | 608 | 25 |
| C52 | 60 | 3185 | 2708 | 0 |
| 合計 | 119 | 6204 | 4733 | 105 |

- 列數由 macOS Vision OCR 計數；圖版頁與料號對照表頁不計。同一料號在不同頁或用途會重複成多列。
- 適用 31 型的不重複料號：C51-1 1125、C51-2 522、C52 2084；其中零件表「原廠料號」欄沒有的分別是 751、285、1507。差額大多是小五金、別版、左右件、總成號與替代品，逐列人工歸類後才是上面各表。
- 機型欄讀不清的 105 列沒有逐列回影像，可能漏掉少數 31 型件。
- **料號對過單件照的頁**（印刷頁）：C51-1 p.4、6、12、14、16、18、52、72、76、82、84、92、94、100、102、104、108、110、114、116、118、124、126、128、130、132、154、202、232；C51-2 p.236、238、242、244、246、248、254、256、258、268、270、272；C52 p.2、10、14、16、24、28、30、46、48、54、62、64、66、76、78、82、94、108、126、134、140。其餘頁只靠 OCR。

**沒有逐列核對的頁**

| 型錄 | 印刷頁 | 理由 |
|---|---|---|
| C51-1 | 8–9、20–51 的鍵盤替代排列與附件、54–71、74–75、78–81、88–91、98–99、106–107、112–113、134–153、156–201 | 標題列沒有 31，或只有 29／30／32 專用；p.51、81、207 是料號對照表 |
| C51-2 | 241 | 組立圖引線 |
| C51-2 | 277–335 | 已有人盤點，見 `research/pn_checked_20261224_n1.csv` |
| C52 | 45、71–73 的 cicero／advertising knife 部分、85、111–125 的瓦斯鍋、139 的 42 em 凸輪 | 42 em、瓦斯或特殊字體專用 |
| C52 | 155 以後 | 螺絲、銷、彈簧附表與索引，不是機構頁 |

