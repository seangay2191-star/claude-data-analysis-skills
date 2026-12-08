---
name: "binder-complex-figures"
description: "Render publication figures of protein-binder complexes (target as surface, binder as cartoon) from AlphaFold or PDB files, batch and headless, using Mol*."
---

# Binder complex figures

Renders protein-binder complexes in the "target as molecular surface, binder as cartoon" style used for de novo binder papers, headlessly with Mol*. No GUI, no clicking, deterministic across a whole design set so panels in one figure match each other.

Style reference: Fig. 5 of Didi et al., *Latent generative search unlocks de novo design of untapped biomolecular interactions at scale*, bioRxiv 2026.09.12.751118, whose panel legends specify target surface with binder cartoon.

## When to use

- A folder of AlphaFold2 / AlphaFold3 / Boltz / RoseTTAFold complex predictions needs figure-ready renders.
- Panels must look consistent across many designs.
- Someone asks for "the Mol* look" or an illustrative surface-plus-cartoon render.

Do not use for interactive exploration (open the structure in the Mol* web viewer instead) or for trajectory movies.

## Setup

```bash
mkdir -p structure-renders && cd structure-renders
npm init -y
npm install molstar gl pngjs jpeg-js
```

Headless WebGL needs a display. On Linux, prefix every run with `xvfb-run -a` and make sure `xvfb` is installed. On macOS, run `node` directly. `gl` (headless-gl) installs from a prebuilt binary on common platforms; where it compiles from source it needs build tools, and Node 20 is a safer pin than the newest release.

Verify the context works before rendering anything:

```bash
xvfb-run -a node -e "const c=require('gl')(32,32,{});console.log(c?'GL OK':'GL FAILED')"
```

## Workflow

**1. Inspect chains before rendering.** Never assume which chain is the target. Auto-detection takes the largest polymer chain as target and everything else as binder, which is right for a kinase plus a peptide but wrong whenever the binder is the bigger chain or the file holds several copies.

```bash
python3 -I -c "
import sys
from collections import OrderedDict
ch=OrderedDict()
for line in open(sys.argv[1]):
    if line[:6] in ('ATOM  ','HETATM'):
        ch.setdefault(line[21],set()).add(line[22:27])
for k,v in ch.items(): print('chain',k,len(v),'residues')
" model.pdb
```

Report the chain sizes to the user and say which chain the renderer will treat as target.

**2. Render one structure, look at it, then batch.** Check the first image before committing to a long run.

**3. Write the script** below to `render_structures.js`, verbatim. It is tested; do not retype it from memory.

## Usage

```bash
# one structure
xvfb-run -a node render_structures.js --in model.cif --out figs

# a whole directory, only the top-ranked models
xvfb-run -a node render_structures.js --in af_outputs --out figs --recursive --pattern model_0

# transparent surface so a buried peptide reads through, four angles to choose from
xvfb-run -a node render_structures.js --in model.cif --out figs --surface-alpha 0.5 --views 4
```

## Looks

`--look paper` is flat and matte. `--look sharp` (default) adds gloss, contrast and cast shadows; on a test case it raised luminance standard deviation from 64.2 to 73.9, about 15 percent more global contrast.

| Knob | paper | sharp | Effect |
|---|---|---|---|
| `--roughness` | 1.0 | 0.35 | Lower is glossier. Most of the shine |
| `--metalness` | 0 | 0.1 | Specular bite on highlights |
| `--exposure` | 1.0 | 1.15 | Overall brightness |
| ambient fill | 0.4 | 0.28 | Less fill means deeper shadows |
| `--shadow` | off | on | Cast shadows in crevices |
| `--sharpness` | 0 | 0.6 | Contrast-adaptive sharpening |

If `sharp` reads as too harsh, `--no-shadow` or `--roughness 0.6` lands between the two.

## Verified gotchas

Each of these cost a debugging cycle. They fail silently, producing a plausible-looking image rather than an error.

1. **Merge the renderer options onto the library defaults.** Passing a bare `{ transparentBackground: false }` as `imagePass` drops `multiSample` and renders an empty black frame. Always spread `defaultImagePassParams()` first.
2. **Commit before resetting the camera.** `requestCameraReset()` before the first `commit(true)` leaves the scene bounding sphere at zero and the image blank. Order is: commit, reset, commit.
3. **SMAA antialiasing renders an empty frame** through the headless image pass, because it conflicts with multisampling. Use FXAA, and get crispness from contrast-adaptive sharpening plus rendering large and downsampling.
4. **The `plddt-confidence` color theme reads `ma_qa_metric` records, which exist only in mmCIF.** On a PDB file it finds no data and paints the whole binder one flat color that looks like a real confidence result. The script warns and falls back. For real pLDDT coloring, export mmCIF.
5. **Orient the camera deliberately.** Mol*'s automatic reset picks an arbitrary rotation, so the binder is as likely to sit behind the target as in front. The script points the camera down the target-to-binder centroid axis.
6. **Path-traced illumination does not accumulate headlessly.** `--look illum` renders without error but needs many frames via the animation loop; measured against `paper` it differed by an RMS of 9.2 with slightly *lower* contrast, versus 22.8 for `sharp`. Do not recommend it as the premium option.

## Multi-panel figures

For a figure row comparing several binders against one target, independent auto-orientation is wrong: each target copy sits at a slightly different angle and readers see that as a difference in the biology. Superpose all structures on the target chain first, then render every panel from one shared camera so only the binder changes. The script does not do the alignment step; do it beforehand with the user's tool of choice.

## Not included

Turntable video and an interactive camera-picking viewer are natural extensions but are not built or tested here. Do not claim they work.

## The script

Write verbatim to `render_structures.js`:

```javascript
#!/usr/bin/env node
/*
 * render_structures.js
 * Batch-render protein-binder complexes (mmCIF/PDB) as target surface + binder cartoon,
 * headlessly with Mol*. See SKILL.md for setup and gotchas.
 *
 * USAGE:  xvfb-run -a node render_structures.js --in <dir-or-file> --out <dir> [options]
 *         (drop xvfb-run on macOS)
 *
 * OPTIONS
 *   --in <path>            Input file or directory (required)
 *   --out <path>           Output directory (default: ./renders)
 *   --recursive            Recurse into subdirectories
 *   --pattern <regex>      Only files whose name matches (e.g. "model_0")
 *   --target <chains>      Target chain ids, comma separated (default: largest polymer chain)
 *   --binder <chains>      Binder chain ids (default: all remaining polymer chains)
 *   --width / --height     Pixels (default 2400)
 *   --target-color <hex>   Default C8C8C8
 *   --binder-color <hex|plddt>  Default 2B6CB0
 *   --surface-alpha <0-1>  Default 1.0; ~0.5 for the transparent-surface look
 *   --no-ligand            Skip ligands/heteroatoms
 *   --no-orient            Skip target->binder camera orientation
 *   --plain                Disable outline + occlusion
 *   --transparent          Transparent background
 *   --views <n>            n views rotated about the vertical axis
 *   --tiff                 Also write 300-dpi TIFF (needs python3 + Pillow)
 *   --look <paper|sharp|illum>   Default sharp
 *   --exposure / --roughness / --metalness / --sharpness / --shadow / --no-shadow
 */

const fs = require('fs');
const path = require('path');
const { execFileSync } = require('child_process');

const gl = require('gl');
const pngjs = require('pngjs');
let jpegjs = undefined;
try { jpegjs = require('jpeg-js'); } catch (e) { /* optional */ }

const { HeadlessPluginContext } = require('molstar/lib/commonjs/mol-plugin/headless-plugin-context');
const { DefaultPluginSpec } = require('molstar/lib/commonjs/mol-plugin/spec');
const {
    defaultCanvas3DParams,
    defaultImagePassParams,
    STYLIZED_POSTPROCESSING,
} = require('molstar/lib/commonjs/mol-plugin/util/headless-screenshot');
const { MolScriptBuilder: MS } = require('molstar/lib/commonjs/mol-script/language/builder');
const { Color } = require('molstar/lib/commonjs/mol-util/color');
const { StructureElement, StructureProperties } = require('molstar/lib/commonjs/mol-model/structure');
const { Vec3 } = require('molstar/lib/commonjs/mol-math/linear-algebra');

// ---------------------------------------------------------------- arguments

function parseArgs(argv) {
    const a = {
        in: null, out: 'renders', recursive: false, pattern: null,
        target: null, binder: null,
        width: 2400, height: 2400,
        targetColor: 'C8C8C8', binderColor: '2B6CB0',
        surfaceAlpha: 1.0,
        ligand: true, stylized: true, transparent: false,
        orient: true, views: 1, tiff: false,
        look: 'sharp',
        exposure: null, roughness: null, metalness: null, sharpness: null, shadow: null,
    };
    for (let i = 2; i < argv.length; i++) {
        const k = argv[i];
        const next = () => {
            const v = argv[++i];
            if (v === undefined) throw new Error(`Missing value for ${k}`);
            return v;
        };
        switch (k) {
            case '--in': a.in = next(); break;
            case '--out': a.out = next(); break;
            case '--recursive': a.recursive = true; break;
            case '--pattern': a.pattern = new RegExp(next()); break;
            case '--target': a.target = next().split(',').map(s => s.trim()).filter(Boolean); break;
            case '--binder': a.binder = next().split(',').map(s => s.trim()).filter(Boolean); break;
            case '--width': a.width = parseInt(next(), 10); break;
            case '--height': a.height = parseInt(next(), 10); break;
            case '--target-color': a.targetColor = next().replace(/^#/, ''); break;
            case '--binder-color': a.binderColor = next().replace(/^#/, ''); break;
            case '--surface-alpha': a.surfaceAlpha = parseFloat(next()); break;
            case '--no-ligand': a.ligand = false; break;
            case '--no-orient': a.orient = false; break;
            case '--plain': a.stylized = false; break;
            case '--transparent': a.transparent = true; break;
            case '--views': a.views = Math.max(1, parseInt(next(), 10)); break;
            case '--tiff': a.tiff = true; break;
            case '--look': a.look = next(); break;
            case '--exposure': a.exposure = parseFloat(next()); break;
            case '--roughness': a.roughness = parseFloat(next()); break;
            case '--metalness': a.metalness = parseFloat(next()); break;
            case '--sharpness': a.sharpness = parseFloat(next()); break;
            case '--shadow': a.shadow = true; break;
            case '--no-shadow': a.shadow = false; break;
            case '-h': case '--help': printHelpAndExit(0); break;
            default: throw new Error(`Unknown option: ${k}`);
        }
    }
    if (!a.in) printHelpAndExit(1, 'Error: --in is required.');
    if (!(a.surfaceAlpha >= 0 && a.surfaceAlpha <= 1)) throw new Error('--surface-alpha must be between 0 and 1');
    return a;
}

function printHelpAndExit(code, msg) {
    if (msg) console.error(msg);
    const header = fs.readFileSync(__filename, 'utf8').split('*/')[0];
    console.error(header.replace(/^\/\*|^ \* ?/gm, ''));
    process.exit(code);
}

// -------------------------------------------------------------- look presets

const LOOKS = {
    paper: {
        material: { metalness: 0, roughness: 1.0, bumpiness: 0 },
        renderer: { exposure: 1.0, ambientIntensity: 0.4, lightIntensity: 0.6 },
        sharpening: 0, shadow: false, illumination: false,
    },
    // NOTE: SMAA renders an empty frame through the headless image pass (conflicts with
    // multisampling), so FXAA stays on and crispness comes from CAS plus downsampling.
    sharp: {
        material: { metalness: 0.1, roughness: 0.35, bumpiness: 0 },
        renderer: { exposure: 1.15, ambientIntensity: 0.28, lightIntensity: 0.8 },
        sharpening: 0.6, shadow: true, illumination: false,
    },
    // Path tracing does not accumulate in a single headless commit; see SKILL.md.
    illum: {
        material: { metalness: 0.05, roughness: 0.45, bumpiness: 0 },
        renderer: { exposure: 1.1, ambientIntensity: 0.35, lightIntensity: 0.7 },
        sharpening: 0.3, shadow: false, illumination: true,
    },
};

function resolveLook(args) {
    const base = LOOKS[args.look];
    if (!base) throw new Error(`Unknown --look "${args.look}" (use paper, sharp or illum)`);
    const look = JSON.parse(JSON.stringify(base));
    if (args.metalness !== null) look.material.metalness = args.metalness;
    if (args.roughness !== null) look.material.roughness = args.roughness;
    if (args.exposure !== null) look.renderer.exposure = args.exposure;
    if (args.sharpness !== null) look.sharpening = args.sharpness;
    if (args.shadow !== null) look.shadow = args.shadow;
    return look;
}

function canvasParamsFor(look) {
    const base = defaultCanvas3DParams();
    return {
        ...base,
        renderer: {
            ...base.renderer,
            exposure: look.renderer.exposure,
            ambientIntensity: look.renderer.ambientIntensity,
            light: [{ inclination: 150, azimuth: 320, color: 0xFFFFFF, intensity: look.renderer.lightIntensity }],
        },
        illumination: look.illumination
            ? { enabled: true, maxIterations: 32, denoise: true, shadowEnable: true, bounces: 4 }
            : { enabled: false },
    };
}

function postprocessingFor(args, look) {
    return {
        occlusion: args.stylized ? STYLIZED_POSTPROCESSING.occlusion : { name: 'off', params: {} },
        outline: args.stylized ? STYLIZED_POSTPROCESSING.outline : { name: 'off', params: {} },
        antialiasing: { name: 'fxaa', params: { edgeThresholdMin: 0.0312, edgeThresholdMax: 0.063, iterations: 12, subpixelQuality: 0.3 } },
        sharpening: look.sharpening > 0
            ? { name: 'on', params: { sharpness: look.sharpening, denoise: true } }
            : { name: 'off', params: {} },
        shadow: look.shadow
            ? { name: 'on', params: { steps: 1, maxDistance: 3, tolerance: 1.0 } }
            : { name: 'off', params: {} },
    };
}

// ------------------------------------------------------------ file handling

const STRUCTURE_EXT = new Set(['.cif', '.mmcif', '.bcif', '.pdb', '.ent']);
const DEFAULT_BINDER_COLOR = '2B6CB0';

function collectInputs(target, recursive, pattern) {
    const st = fs.statSync(target);
    if (st.isFile()) return [target];
    const out = [];
    const walk = (dir) => {
        for (const entry of fs.readdirSync(dir, { withFileTypes: true })) {
            const p = path.join(dir, entry.name);
            if (entry.isDirectory()) { if (recursive) walk(p); continue; }
            if (!STRUCTURE_EXT.has(path.extname(entry.name).toLowerCase())) continue;
            if (pattern && !pattern.test(entry.name)) continue;
            out.push(p);
        }
    };
    walk(target);
    return out.sort();
}

function formatFor(file) {
    const ext = path.extname(file).toLowerCase();
    if (ext === '.pdb' || ext === '.ent') return { format: 'pdb', binary: false };
    if (ext === '.bcif') return { format: 'mmcif', binary: true };
    return { format: 'mmcif', binary: false };
}

// -------------------------------------------------------- structure helpers

function polymerChainStats(structure) {
    const stats = new Map();
    const loc = StructureElement.Location.create(structure);
    for (const unit of structure.units) {
        loc.unit = unit;
        const elements = unit.elements;
        for (let i = 0, il = elements.length; i < il; i++) {
            loc.element = elements[i];
            let entityType;
            try { entityType = StructureProperties.entity.type(loc); } catch (e) { entityType = 'polymer'; }
            if (entityType !== 'polymer') continue;
            const asym = StructureProperties.chain.label_asym_id(loc);
            const auth = StructureProperties.chain.auth_asym_id(loc);
            const seqId = StructureProperties.residue.label_seq_id(loc);
            let s = stats.get(asym);
            if (!s) { s = { asym, auth, residues: new Set(), sum: [0, 0, 0], atoms: 0 }; stats.set(asym, s); }
            s.residues.add(seqId);
            s.sum[0] += StructureProperties.atom.x(loc);
            s.sum[1] += StructureProperties.atom.y(loc);
            s.sum[2] += StructureProperties.atom.z(loc);
            s.atoms++;
        }
    }
    return [...stats.values()]
        .map(s => ({
            asym: s.asym, auth: s.auth, n: s.residues.size,
            centroid: Vec3.create(s.sum[0] / s.atoms, s.sum[1] / s.atoms, s.sum[2] / s.atoms),
        }))
        .sort((a, b) => b.n - a.n || a.asym.localeCompare(b.asym));
}

function meanCentroid(chains, ids) {
    const sel = chains.filter(c => ids.includes(c.asym));
    const acc = Vec3.create(0, 0, 0);
    for (const c of sel) Vec3.add(acc, acc, c.centroid);
    return sel.length ? Vec3.scale(acc, acc, 1 / sel.length) : null;
}

function polymerChainExpression(chains) {
    return MS.struct.generator.atomGroups({
        'chain-test': MS.core.set.has([MS.set(...chains), MS.ammp('label_asym_id')]),
        'entity-test': MS.core.rel.eq([MS.ammp('entityType'), 'polymer']),
    });
}

// ------------------------------------------------------------------ camera

/** Point the camera down the target -> binder axis so the binder is not hidden. */
function orientToBinder(camera, targetCentroid, binderCentroid) {
    const st = camera.state;
    const dir = Vec3.sub(Vec3(), binderCentroid, targetCentroid);
    if (Vec3.magnitude(dir) < 1e-3) return false;
    Vec3.normalize(dir, dir);

    const dist = Vec3.distance(st.position, st.target);
    const position = Vec3.scaleAndAdd(Vec3(), st.target, dir, dist);

    const seed = Math.abs(Vec3.dot(dir, Vec3.create(0, 1, 0))) > 0.95
        ? Vec3.create(1, 0, 0)
        : Vec3.create(0, 1, 0);
    const right = Vec3.normalize(Vec3(), Vec3.cross(Vec3(), dir, seed));
    const up = Vec3.normalize(Vec3(), Vec3.cross(Vec3(), right, dir));

    camera.setState({ ...st, position, up });
    return true;
}

/** Rodrigues rotation of the camera about the world up axis through the target. */
function rotateCameraAboutUp(camera, radians) {
    const st = camera.state;
    const axis = Vec3.normalize(Vec3(), st.up);
    const rel = Vec3.sub(Vec3(), st.position, st.target);

    const cos = Math.cos(radians), sin = Math.sin(radians);
    const term1 = Vec3.scale(Vec3(), rel, cos);
    const term2 = Vec3.scale(Vec3(), Vec3.cross(Vec3(), axis, rel), sin);
    const term3 = Vec3.scale(Vec3(), axis, Vec3.dot(axis, rel) * (1 - cos));
    const rotated = Vec3.add(Vec3(), Vec3.add(Vec3(), term1, term2), term3);

    camera.setState({ ...st, position: Vec3.add(Vec3(), st.target, rotated) });
}

// ------------------------------------------------------------------- render

async function renderFile(plugin, file, args, outDir, look) {
    await plugin.clear();

    const { format, binary } = formatFor(file);
    const raw = binary ? new Uint8Array(fs.readFileSync(file)) : fs.readFileSync(file, 'utf8');

    const data = await plugin.builders.data.rawData({ data: raw });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, format);
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);

    const chains = polymerChainStats(structure.data);
    if (chains.length === 0) throw new Error('no polymer chains found');

    let targetChains, binderChains;
    if (args.target || args.binder) {
        targetChains = args.target ?? chains.map(c => c.asym).filter(a => !args.binder.includes(a));
        binderChains = args.binder ?? chains.map(c => c.asym).filter(a => !args.target.includes(a));
    } else {
        targetChains = [chains[0].asym];
        binderChains = chains.slice(1).map(c => c.asym);
    }
    targetChains = targetChains.filter(c => chains.some(x => x.asym === c));
    binderChains = binderChains.filter(c => chains.some(x => x.asym === c));

    if (targetChains.length === 0) throw new Error('no target chains after filtering');
    const chainSummary = chains.map(c => `${c.asym}(auth ${c.auth}):${c.n}aa`).join(' ');

    const targetComp = await plugin.builders.structure.tryCreateComponentFromExpression(
        structure, polymerChainExpression(targetChains), 'target', { label: 'Target' });
    if (targetComp) {
        await plugin.builders.structure.representation.addRepresentation(targetComp, {
            type: 'molecular-surface',
            typeParams: {
                alpha: args.surfaceAlpha,
                quality: 'high',
                ignoreHydrogens: true,
                doubleSided: true,
                material: look.material,
            },
            color: 'uniform',
            colorParams: { value: Color(parseInt(args.targetColor, 16)) },
        });
    }

    if (binderChains.length > 0) {
        const binderComp = await plugin.builders.structure.tryCreateComponentFromExpression(
            structure, polymerChainExpression(binderChains), 'binder', { label: 'Binder' });
        if (binderComp) {
            // plddt-confidence reads ma_qa_metric records, which exist only in mmCIF. On a
            // PDB it finds no data and silently paints one flat color. Fall back loudly.
            let wantPlddt = args.binderColor.toLowerCase() === 'plddt';
            let binderHex = wantPlddt ? DEFAULT_BINDER_COLOR : args.binderColor;
            if (wantPlddt && format !== 'mmcif') {
                console.warn('    ! --binder-color plddt needs mmCIF input (ma_qa_metric records); ' +
                    `PDB B-factors are not read by that theme. Using #${DEFAULT_BINDER_COLOR} instead.`);
                wantPlddt = false;
            }
            await plugin.builders.structure.representation.addRepresentation(binderComp, {
                type: 'cartoon',
                typeParams: { alpha: 1.0, quality: 'high', material: look.material },
                color: wantPlddt ? 'plddt-confidence' : 'uniform',
                colorParams: wantPlddt ? {} : { value: Color(parseInt(binderHex, 16)) },
            });
        }
    }

    if (args.ligand) {
        const ligandComp = await plugin.builders.structure.tryCreateComponentStatic(structure, 'ligand');
        if (ligandComp) {
            await plugin.builders.structure.representation.addRepresentation(ligandComp, {
                type: 'ball-and-stick',
                typeParams: { quality: 'high' },
                color: 'element-symbol',
                colorParams: { carbonColor: { name: 'element-symbol', params: {} } },
            });
        }
    }

    const post = postprocessingFor(args, look);
    const stem = path.basename(file).replace(/\.(cif|mmcif|bcif|pdb|ent)$/i, '');
    const written = [];

    // Commit first so geometry exists and the bounding sphere is real, then frame,
    // then commit the new camera. Resetting before the first commit renders blank.
    plugin.canvas3d.commit(true);
    plugin.canvas3d.requestCameraReset();
    plugin.canvas3d.commit(true);

    let oriented = false;
    if (args.orient && binderChains.length > 0) {
        const tc = meanCentroid(chains, targetChains);
        const bc = meanCentroid(chains, binderChains);
        if (tc && bc) {
            oriented = orientToBinder(plugin.canvas3d.camera, tc, bc);
            plugin.canvas3d.commit(true);
        }
    }

    for (let v = 0; v < args.views; v++) {
        if (v > 0) {
            rotateCameraAboutUp(plugin.canvas3d.camera, (2 * Math.PI) / args.views);
            plugin.canvas3d.commit(true);
        }
        const suffix = args.views > 1 ? `_view${String(v + 1).padStart(2, '0')}` : '';
        const outPath = path.join(outDir, `${stem}${suffix}.png`);
        await plugin.saveImage(outPath, { width: args.width, height: args.height }, post, 'png');
        written.push(outPath);
    }

    return { chainSummary, targetChains, binderChains, written, oriented };
}

// --------------------------------------------------------------- TIFF (opt)

function toTiff(pngPaths) {
    const script = `
import sys
from PIL import Image
for p in sys.argv[1:]:
    img = Image.open(p)
    out = p[:-4] + '.tiff'
    img.save(out, format='TIFF', dpi=(300, 300), compression='tiff_lzw')
    print(out)
`;
    try {
        const res = execFileSync('python3', ['-I', '-c', script, ...pngPaths], { encoding: 'utf8' });
        return res.trim().split('\n').filter(Boolean);
    } catch (e) {
        console.warn('  ! TIFF conversion skipped (needs python3 with Pillow): ' + (e.message || e));
        return [];
    }
}

// -------------------------------------------------------------------- main

async function main() {
    const args = parseArgs(process.argv);
    const files = collectInputs(args.in, args.recursive, args.pattern);
    if (files.length === 0) {
        console.error(`No structure files found under ${args.in}`);
        process.exit(1);
    }
    fs.mkdirSync(args.out, { recursive: true });

    // Both of these MUST be merged onto the library defaults, not replaced. A bare
    // { transparentBackground: false } drops multiSample and renders an empty frame.
    const look = resolveLook(args);
    const plugin = new HeadlessPluginContext(
        { gl, pngjs, 'jpeg-js': jpegjs },
        DefaultPluginSpec(),
        { width: args.width, height: args.height },
        {
            canvas: canvasParamsFor(look),
            imagePass: { ...defaultImagePassParams(), transparentBackground: args.transparent },
        },
    );
    await plugin.init();

    console.log(`Rendering ${files.length} structure(s) at ${args.width}x${args.height}` +
        `${args.views > 1 ? `, ${args.views} views each` : ''}, look="${args.look}"\n`);

    const allPngs = [];
    let failures = 0;
    try {
        for (const file of files) {
            process.stdout.write(`- ${path.relative(process.cwd(), file)}\n`);
            try {
                const r = await renderFile(plugin, file, args, args.out, look);
                console.log(`    chains: ${r.chainSummary}`);
                console.log(`    target: ${r.targetChains.join(',')}   binder: ${r.binderChains.join(',') || '(none)'}`);
                for (const w of r.written) console.log(`    wrote ${w}`);
                allPngs.push(...r.written);
            } catch (e) {
                failures++;
                console.error(`    FAILED: ${e.message || e}`);
            }
        }
    } finally {
        plugin.dispose();
    }

    if (args.tiff && allPngs.length) {
        console.log('\nConverting to 300-dpi TIFF...');
        for (const t of toTiff(allPngs)) console.log(`    wrote ${t}`);
    }

    console.log(`\nDone. ${allPngs.length} image(s) written to ${args.out}` +
        `${failures ? `, ${failures} structure(s) failed` : ''}.`);
    process.exit(failures ? 2 : 0);
}

main().catch(e => { console.error(e); process.exit(1); });
```