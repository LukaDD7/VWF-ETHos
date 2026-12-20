/** Format the verified Phase 5.2 packet into the five clinical review worksheets. */
import fs from "node:fs/promises";
import path from "node:path";
import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";

const [inputPath, outputPath, previewDir] = process.argv.slice(2);
const packet = JSON.parse(await fs.readFile(inputPath, "utf8"));
const workbook = Workbook.create();
const font = "Helvetica Neue";
const ink = "#233B50";
const muted = "#4B6474";
const line = "#B1C4CE";
const section = "#E7EFF3";
const header = "#F2F2F2";
const blank = "#FFFFFF";
const edit = "#FFF4D6";
const bodyStart = 7;

function clean(value) {
  if (typeof value !== "string") return value;
  const safe = value.replace(/[\x00-\x08\x0b\x0c\x0e-\x1f]/g, "\uFFFD");
  return safe.startsWith("=") ? "'" + safe : safe;
}

function titledSheet(name, title, widths, note) {
  const sheet = workbook.worksheets.add(name);
  sheet.showGridLines = false;
  sheet.getRange("A:A").format.columnWidth = 2.83203125;
  widths.forEach((width, index) => {
    sheet.getRangeByIndexes(1, index + 1, 1, 1).format.columnWidthPx = width;
  });
  const titleBand = sheet.getRangeByIndexes(1, 1, 1, widths.length);
  titleBand.format.rowHeight = 23;
  titleBand.format.borders = { bottom: { style: "thin", color: line } };
  const titleCell = sheet.getRange("B2");
  titleCell.values = [[title]];
  titleCell.format.font = { name: font, size: 14, bold: true, color: ink };
  titleCell.format.verticalAlignment = "center";
  if (note) {
    const notes = Array.isArray(note) ? note : [note];
    for (const [index, text] of notes.entries()) {
      const cell = sheet.getCell(4 + index, 1);
      cell.values = [[text]];
      cell.format.rowHeight = 17;
      cell.format.font = { name: font, size: 10, color: muted, italic: true };
      cell.format.verticalAlignment = "center";
    }
  }
  return sheet;
}

function visualLines(value, width) {
  if (typeof value !== "string") return 1;
  return value.split("\n").reduce((total, chunk) => {
    const wide = chunk.match(/[^\x00-\xff]/gu)?.length ?? 0;
    const pixels = (chunk.length - wide) * 6.4 + wide * 13.5;
    return total + Math.max(1, Math.ceil(pixels / (width - 16)));
  }, 0);
}

function setRowHeights(sheet, start, rows, widths) {
  for (const [rowIndex, row] of rows.entries()) {
    const lines = Math.max(1, ...row.map((value, i) => visualLines(value, widths[i])));
    const height = lines === 1 ? 14 : Math.min(400, lines * 14 + 4);
    sheet.getCell(start + rowIndex - 1, 1).format.rowHeight = height;
  }
}

function writeTable(sheet, { start, headers, rows, widths, tableName, numeric = [], editable = [] }) {
  const cols = headers.length;
  const region = sheet.getRangeByIndexes(start - 1, 1, rows.length + 1, cols);
  region.values = [headers, ...rows].map((row) => row.map(clean));
  region.format.font = { name: font, size: 10, color: ink };
  region.format.fill = blank;
  region.format.verticalAlignment = "center";
  region.format.wrapText = true;
  region.format.horizontalAlignment = "left";

  const headings = sheet.getRangeByIndexes(start - 1, 1, 1, cols);
  headings.format.fill = header;
  headings.format.font = { name: font, size: 10, color: ink, bold: true };
  headings.format.horizontalAlignment = "center";
  headings.format.borders = { bottom: { style: "thin", color: line } };
  headings.format.rowHeight = tableName ? 28 : 18;
  if (!rows.length) return start + 1;

  const bodyRange = sheet.getRangeByIndexes(start, 1, rows.length, cols);
  bodyRange.format.borders = { insideHorizontal: { style: "thin", color: "#E5EBEE" } };
  for (const index of numeric) {
    const numbers = sheet.getRangeByIndexes(start, index + 1, rows.length, 1);
    numbers.setNumberFormat("#,##0");
    numbers.format.horizontalAlignment = "right";
  }
  for (const index of editable) {
    sheet.getRangeByIndexes(start, index + 1, rows.length, 1).format.fill = edit;
  }
  setRowHeights(sheet, start + 1, rows, widths);
  if (tableName) {
    const table = sheet.tables.add(region.address, true, tableName);
    table.style = "TableStyleLight1";
    table.showBandedRows = false;
    table.showFilterButton = true;
  }
  return start + rows.length + 1;
}

function sectionHeading(sheet, row, text, count) {
  const band = sheet.getRangeByIndexes(row - 1, 1, 1, count);
  band.format.fill = section;
  band.format.font = { name: font, size: 10, color: ink, bold: true };
  band.format.verticalAlignment = "center";
  band.format.rowHeight = 18;
  sheet.getCell(row - 1, 1).values = [[text]];
}

const [summaryName, variantName, caseName, conflictName, signoffName] = packet.sheet_names;
const summaryWidths = [239, 210, 528];
const summary = titledSheet(summaryName, "VWF 外显子 28 医生审阅总览", summaryWidths, packet.snapshot);
let next = bodyStart;
for (const block of packet.summary_tables) {
  if (block.title) {
    sectionHeading(summary, next + 1, block.title, summaryWidths.length);
    next += 2;
  }
  next = writeTable(summary, {
    start: next, headers: block.headers, rows: block.rows, widths: summaryWidths,
    numeric: block.headers[1] === "数量" || block.headers[1] === "变异数" ? [1] : [],
  });
}

const variantWidths = [
  132, 130, 76, 132, 74, 174, 97, 144, 412, 142, 102, 148, 90, 74, 365, 538, 386, 132, 290, 195,
];
const variant = titledSheet(variantName, "06A 变异致病性重评", variantWidths, [
  "按 HGVS 查找变异。人工复核时请核对采纳证据、排除原因与原文定位。",
  "Tavtigian 积分为辅助结果。专家签字使用最右侧的变异卡 ID。",
]);
writeTable(variant, {
  start: bodyStart, tableName: "VariantCards06A", widths: variantWidths, rows: packet.variants,
  headers: [
    "HGVS c.", "HGVS p.", "候选分类", "重评状态", "采纳数", "采纳代码", "Tavtigian 分",
    "文献覆盖", "冲突与复核原因", "评估亚型范围", "遗传模式", "ClinVar 原标签",
    "HGMD 原标签", "排除数", "排除原因", "采纳证据与定位", "待补证据",
    "专家签字结论", "变异卡 ID", "allele_key",
  ],
  numeric: [4, 6, 13],
});
variant.freezePanes.freezeRows(bodyStart);
variant.freezePanes.freezeColumns(3);

const caseWidths = [
  260, 142, 160, 119, 120, 151, 83, 129, 126, 203, 278, 516, 391, 431, 142, 110, 339, 217,
];
const cases = titledSheet(caseName, "06B 病例与家系证据", caseWidths, [
  "实验室表型、作者最终亚型和 06B 候选分别呈现。正式复核使用病例 ID。",
  "跨论文重叠列标记疑似共享病例。全队列的对应病例 ID 与判据见总览。",
]);
writeTable(cases, {
  start: bodyStart, tableName: "CaseCards06B", widths: caseWidths, rows: packet.cases,
  headers: [
    "病例 ID", "命中 pilot HGVS", "队列或文献", "实验室表型", "作者最终亚型", "06B 候选",
    "待复核", "合子性", "相位", "跨论文疑似重叠", "多聚体方法与结果", "来源化验值、单位与状态",
    "支持所见与鉴别", "复核原因与待补检测", "来源脚注", "PMID", "来源定位", "等位基因 ID",
  ],
});
cases.freezePanes.freezeRows(bodyStart);
cases.freezePanes.freezeColumns(3);

const conflictWidths = [207, 138, 116, 360, 271, 539, 127, 297, 277];
const conflicts = titledSheet(conflictName, "冲突与待复核记录", conflictWidths, [
  "可签字项目提供签字目标 ID。技术回执保留在表中供追溯。",
  "同一目标可以有多条复核记录。在签字页填写该目标的一行。",
]);
writeTable(conflicts, {
  start: bodyStart, tableName: "ReviewConflicts", widths: conflictWidths, rows: packet.conflicts,
  headers: [
    "变异或病例", "日志条目 ID", "目标类型", "冲突或复核原因", "AI 候选",
    "来源、原文或待补证据", "专家签字结论", "签字目标 ID", "日志原始目标 ID",
  ],
});
conflicts.freezePanes.freezeRows(bodyStart);
conflicts.freezePanes.freezeColumns(3);

const signoffWidths = [125, 297, 149, 149, 218, 180, 128, 222, 153];
const signoff = titledSheet(signoffName, "专家签字 | Expert Signoff", signoffWidths, [
  "按 target_id 找到目标，填写最终结论、签字人和时间。两位意见不一致时，请填写仲裁说明。",
  "时间按 ISO 文本填写，例如 2026-12-21T09:00:00+08:00。未决定的行留空，回写程序会跳过。",
]);
writeTable(signoff, {
  start: bodyStart, tableName: "ExpertSignoff", widths: signoffWidths, rows: packet.signoff,
  headers: packet.signoff_fields, editable: [2, 3, 4, 5, 6, 7],
});
const end = bodyStart + packet.signoff.length;
signoff.getRange(`B${bodyStart + 1}:J${end}`).setNumberFormat("@");
signoff.getRange(`B${bodyStart + 1}:B${end}`).dataValidation = {
  rule: { type: "list", values: packet.target_types },
};
signoff.getRange(`J${bodyStart + 1}:J${end}`).dataValidation = {
  rule: { type: "list", values: packet.record_types },
};
signoff.freezePanes.freezeRows(bodyStart);
signoff.freezePanes.freezeColumns(3);

workbook.recalculate();
if (previewDir) {
  await fs.mkdir(previewDir, { recursive: true });
  const previews = [
    [summaryName, "A1:D17"], [variantName, "A1:I13"], [caseName, "A1:H12"],
    [conflictName, "A1:G12"], [signoffName, "A1:J11"],
  ];
  for (const [index, [sheetName, range]] of previews.entries()) {
    const preview = await workbook.render({ sheetName, range, scale: 1, format: "png" });
    await fs.writeFile(path.join(previewDir, `sheet-${index + 1}.png`), new Uint8Array(await preview.arrayBuffer()));
  }
}

const xlsx = await SpreadsheetFile.exportXlsx(workbook);
await xlsx.save(outputPath);
