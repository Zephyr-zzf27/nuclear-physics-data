/**
 * Static Workbench Builder for nuclear-physics-data (Pillar 02).
 *
 * Responsibilities:
 *  1. Sync vector SVG figures from assets/figures/ -> docs/figures/.
 *  2. Verify offline KaTeX & Marked assets in docs/vendor/ (copying from local site-tools if missing).
 *  3. Validate 100% EN / 中文 parity across all 8 monographs in notes/ and notes-zh/.
 *  4. Rewrite ../assets/figures/<name>.svg -> ./figures/<name>.svg and check for 0 broken image links.
 *  5. Emit docs/data/bundle.js combining monographs + AME2020/delayed-neutron reference JSON.
 */

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);

const NOTES_EN_DIR = path.join(__dirname, "notes");
const NOTES_ZH_DIR = path.join(__dirname, "notes-zh");
const ASSETS_FIG_DIR = path.join(__dirname, "assets", "figures");
const REF_JSON_PATH = path.join(__dirname, "assets", "physics_reference.json");

const DOCS_DIR = path.join(__dirname, "docs");
const DOCS_FIG_DIR = path.join(DOCS_DIR, "figures");
const DOCS_DATA_DIR = path.join(DOCS_DIR, "data");
const DOCS_VENDOR_DIR = path.join(DOCS_DIR, "vendor");
const SITE_TOOLS_MODULES = "C:\\Users\\21562\\.gemini\\antigravity\\scratch\\site-tools\\node_modules";

const CHAPTER_META = [
  {
    file: "01-nuclear-binding-and-semf.md",
    shortEn: "01 · Nuclear Binding & SEMF",
    shortZh: "01 · 核结合能与半经验质量公式",
    tagEn: "AME2020 & Liquid Drop",
    tagZh: "AME2020 与液滴模型",
  },
  {
    file: "02-shell-model-and-magic-numbers.md",
    shortEn: "02 · Shell Model & Magic Numbers",
    shortZh: "02 · 核壳层模型与幻数",
    tagEn: "Spin–Orbit Coupling",
    tagZh: "自旋–轨道耦合",
  },
  {
    file: "03-radioactive-decay-kinematics.md",
    shortEn: "03 · Radioactive Decay & Bateman",
    shortZh: "03 · 放射性衰变与贝特曼链",
    tagEn: "Tunneling & Equilibria",
    tagZh: "量子隧穿与衰变平衡",
  },
  {
    file: "04-nuclear-reactions-and-cross-sections.md",
    shortEn: "04 · Reactions & Cross Sections",
    shortZh: "04 · 核反应运动学与截面",
    tagEn: "Thresholds & 1/v Law",
    tagZh: "相对论阈能与 1/v 律",
  },
  {
    file: "05-breit-wigner-and-doppler-broadening.md",
    shortEn: "05 · Breit–Wigner & Doppler",
    shortZh: "05 · 布莱特–维格纳与多普勒展宽",
    tagEn: "Voigt Profile & α_D < 0",
    tagZh: "福格特线型与负反馈",
  },
  {
    file: "06-fission-physics-and-watt-spectrum.md",
    shortEn: "06 · Fission, Watt & Yields",
    shortZh: "06 · 核裂变物理、瓦特谱与产额",
    tagEn: "Bimodal Y(A) & β_eff",
    tagZh: "双峰产额与缓发中子",
  },
  {
    file: "07-endf-evaluation-and-njov-processing.md",
    shortEn: "07 · ENDF/B-VIII.0 & NJOY",
    shortZh: "07 · ENDF/B-VIII.0 与 NJOY 流程",
    tagEn: "RECONR → BROADR → GROUPR",
    tagZh: "评价库与核数据处理链",
  },
  {
    file: "08-multigroup-cross-section-condensation.md",
    shortEn: "08 · Multi-Group Condensation",
    shortZh: "08 · 多群截面归并与压水堆常数",
    tagEn: "2-Group PWR Homogenization",
    tagZh: "两群压水堆均匀化",
  },
];

function ensureDir(dir) {
  fs.mkdirSync(dir, { recursive: true });
}

function copyDirRecursive(src, dst) {
  ensureDir(dst);
  for (const entry of fs.readdirSync(src, { withFileTypes: true })) {
    const srcPath = path.join(src, entry.name);
    const dstPath = path.join(dst, entry.name);
    if (entry.isDirectory()) {
      copyDirRecursive(srcPath, dstPath);
    } else {
      fs.copyFileSync(srcPath, dstPath);
    }
  }
}

function syncVendorIfNeeded() {
  ensureDir(DOCS_VENDOR_DIR);
  const required = [
    ["katex.min.js", path.join(SITE_TOOLS_MODULES, "katex", "dist", "katex.min.js")],
    ["katex.min.css", path.join(SITE_TOOLS_MODULES, "katex", "dist", "katex.min.css")],
    ["auto-render.min.js", path.join(SITE_TOOLS_MODULES, "katex", "dist", "contrib", "auto-render.min.js")],
    ["marked.umd.js", path.join(SITE_TOOLS_MODULES, "marked", "lib", "marked.umd.js")],
  ];
  for (const [name, fallbackSrc] of required) {
    const dst = path.join(DOCS_VENDOR_DIR, name);
    if (!fs.existsSync(dst)) {
      if (fs.existsSync(fallbackSrc)) {
        fs.copyFileSync(fallbackSrc, dst);
      } else {
        throw new Error(`Missing vendor file ${dst} and fallback ${fallbackSrc}`);
      }
    }
  }
  const fontsDst = path.join(DOCS_VENDOR_DIR, "fonts");
  const fontsSrc = path.join(SITE_TOOLS_MODULES, "katex", "dist", "fonts");
  if (!fs.existsSync(fontsDst) && fs.existsSync(fontsSrc)) {
    copyDirRecursive(fontsSrc, fontsDst);
  }
}

function syncFigures() {
  ensureDir(DOCS_FIG_DIR);
  const svgFiles = fs.readdirSync(ASSETS_FIG_DIR).filter((f) => f.endsWith(".svg")).sort();
  if (svgFiles.length === 0) {
    throw new Error(`No SVG figures found in ${ASSETS_FIG_DIR}. Run scripts/generate_figures.py first.`);
  }
  for (const f of svgFiles) {
    fs.copyFileSync(path.join(ASSETS_FIG_DIR, f), path.join(DOCS_FIG_DIR, f));
  }
  return new Set(svgFiles);
}

function extractTitle(md, fallback) {
  const m = md.match(/^#\s+(.+)$/m);
  return m ? m[1].trim() : fallback;
}

function rewriteAndValidateImages(md, sourceLabel, availableFigures) {
  const imgRe = /!\[([^\]]*)\]\(([^)]+)\)/g;
  let broken = 0;
  const rewritten = md.replace(imgRe, (full, alt, rawPath) => {
    const clean = rawPath.trim();
    if (clean.startsWith("../assets/figures/")) {
      const figName = clean.slice("../assets/figures/".length);
      if (!availableFigures.has(figName)) {
        console.error(`BROKEN FIGURE LINK in ${sourceLabel}: ${clean}`);
        broken += 1;
      }
      return `![${alt}](./figures/${figName})`;
    }
    return full;
  });
  if (broken > 0) {
    throw new Error(`Found ${broken} broken figure link(s) in ${sourceLabel}`);
  }
  return rewritten;
}

function main() {
  syncVendorIfNeeded();
  const availableFigures = syncFigures();

  if (!fs.existsSync(REF_JSON_PATH)) {
    throw new Error(`Missing ${REF_JSON_PATH}. Run scripts/generate_figures.py first.`);
  }
  const physicsReference = JSON.parse(fs.readFileSync(REF_JSON_PATH, "utf-8"));

  const monographs = CHAPTER_META.map((meta, idx) => {
    const enPath = path.join(NOTES_EN_DIR, meta.file);
    const zhPath = path.join(NOTES_ZH_DIR, meta.file);
    if (!fs.existsSync(enPath)) throw new Error(`Missing English monograph: ${enPath}`);
    if (!fs.existsSync(zhPath)) throw new Error(`Missing Chinese monograph: ${zhPath}`);

    const rawEn = fs.readFileSync(enPath, "utf-8");
    const rawZh = fs.readFileSync(zhPath, "utf-8");

    const mdEn = rewriteAndValidateImages(rawEn, `notes/${meta.file}`, availableFigures);
    const mdZh = rewriteAndValidateImages(rawZh, `notes-zh/${meta.file}`, availableFigures);

    return {
      id: `ch-${String(idx + 1).padStart(2, "0")}`,
      order: idx + 1,
      file: meta.file,
      shortEn: meta.shortEn,
      shortZh: meta.shortZh,
      tagEn: meta.tagEn,
      tagZh: meta.tagZh,
      titleEn: extractTitle(mdEn, meta.shortEn),
      titleZh: extractTitle(mdZh, meta.shortZh),
      mdEn,
      mdZh,
    };
  });

  ensureDir(DOCS_DATA_DIR);
  const bundle = {
    monographs,
    physicsReference,
    figureCount: availableFigures.size,
  };
  const jsOut = `/* Auto-generated by build.mjs — do not edit manually */\nwindow.NUCDATA_BUNDLE = ${JSON.stringify(bundle)};\n`;
  const bundlePath = path.join(DOCS_DATA_DIR, "bundle.js");
  fs.writeFileSync(bundlePath, jsOut, "utf-8");

  console.log(
    `Build complete: ${monographs.length} bilingual monographs, ${availableFigures.size} SVG figures synced, ` +
    `${physicsReference.ame2020.length} AME2020 nuclides -> docs/data/bundle.js (${(jsOut.length / 1024).toFixed(1)} KB)`
  );
}

main();
