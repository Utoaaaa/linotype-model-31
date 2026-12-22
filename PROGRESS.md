# 進度

每輪開始先讀這份檔案與 `verification/results.json`。上限 60 輪。

## 目前狀態
- 目前階段：1（研究資料、parts.csv、timing.csv）
- 已用輪數：0
- 最近一次 `python verify.py --all`：0／83（骨架建立，全部未實作）

## 固定約束（每輪都適用）
- 門檻在 `checks/registry.py`，只能維持或收緊；檢查程式修正要寫入 `verification/CHANGES.md` 並重跑全部。
- 分數退步就還原該輪修改。
- C 級資料一定要有 `research/search_log.md` 的編號。
- 同一項目連續 3 輪沒有改善就換方法；換 3 種方法仍失敗，先做別的。
- 原始掃描檔不進版本庫（`research/raw`、`research/refimg` 已忽略），來源與雜湊在 `research/manifest.json`。

## 每輪紀錄
| 輪 | 階段 | 通過／總數 | 改善 | 剩餘失敗 | 下一步 |
|---|---|---|---|---|---|
| 0 | 準備 | 0／83 | 建立 verify.py、檢查登錄表與門檻、搜尋紀錄 | 全部 | 彙整研究筆記，完成階段 1 |

## 換方法紀錄
（尚無）
