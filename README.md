# 2-RF 遺忘教學

線上版：https://allenlyn05.github.io/unlearn-flow-tutorial/

- 單一 HTML 檔，圖片皆內嵌；外部資源只有 cdnjs 的 KaTeX 0.16.9 與 Google Fonts。
- 支援淺色 / 深色主題。

## 修改內容

請修改 `src/` 底下的檔案，再執行：

```bash
python3 build.py          # 產出 unlearn-flow-tutorial.html
cp unlearn-flow-tutorial.html index.html
```

**不要直接編輯產出的 HTML**（`unlearn-flow-tutorial.html` / `index.html`）。

### 重建需求

- `build.py` 需要 Pillow 與 `markdown-it-py`（用來把附錄 `../1208-unified-theory.md` 轉成 HTML）。
- 附錄原稿與圖片來源都在伺服器上（`/home/vam/derek/...`，包含 `Unlearn-Flow-allen-push`、`Unlearn-Flow-1211-l30k/survey/figs`、`Unlearn-Flow-1212-c1/eval` 等），不在這個 GitHub repo 中，所以只能在伺服器上重建。
- 伺服器上的 repo venv 沒有 `markdown-it-py`，目前是用 `PYTHONPATH` 指到暫存區一個連到 conda 裡 markdown-it 的連結資料夾。暫存區被清掉的話，要重新建這個連結才能重建。
