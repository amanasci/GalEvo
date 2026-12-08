"""Render the pilot at DR8 sampling and run a frozen published AstroPT model."""
import argparse
import importlib.util
import io
import json
import json
from pathlib import Path

from einops import rearrange
import numpy as np
from PIL import Image
from scipy.signal import fftconvolve
import torch

from galaxy_evolution.dataset import GalaxyDataset
from galaxy_evolution.io import sha256, table, write_json
from galaxy_evolution.metadata import COSMOLOGY
from galaxy_evolution.preprocess import legacy_rgb, rebin_flux, save_arrays

BANDS = "grz"
SIZE = 128
PATCH = 16
PIXEL_ARCSEC = .262
N_NOISE = 8
SEED = 20261207
MODELS = {"1m": "0001M_params", "89m": "0089M_params"}
HF_REVISION = "33a28a624b8d06ac8ec24e052179defd73d0a46b"


def spiral_indices(width):
    raster = np.arange(width**2).reshape(width, width)
    rings = []
    while raster.size:
        rings.extend(np.r_[raster[0], raster[1:, -1], raster[-1, :-1][::-1], raster[1:-1, 0][::-1]])
        raster = raster[1:-1, 1:-1]
    return np.array(rings[::-1])


def load_model(folder, weight_path, random_control):
    path = folder / "astropt-v1/model.py"
    spec = importlib.util.spec_from_file_location("astropt_v1_model", path)
    model_source = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model_source)
    checkpoint = torch.load(weight_path, weights_only=True, map_location="cpu", mmap=True)
    conf = model_source.GPTConfig(**checkpoint["model_args"])
    fitted = model_source.GPT(conf, master_process=False)
    fitted.load_state_dict({key.removeprefix("_orig_mod."): val for key, val in checkpoint["model"].items()},
                           strict=True)
    random = None
    if random_control:
        torch.manual_seed(SEED)
        random = model_source.GPT(conf, master_process=False).eval().requires_grad_(False)
    return fitted.eval().requires_grad_(False), random, checkpoint["iter_num"], checkpoint["model_args"]


def pixel_angle(z, scale=.1):
    return scale * 60 / COSMOLOGY.kpc_proper_per_arcmin(z).value


def render(cube, source_z, observed_z, kernel):
    source_scale = pixel_angle(source_z)
    target_scale = pixel_angle(observed_z)
    dim = ((1 + source_z) / (1 + observed_z))**4
    factor = (target_scale / source_scale)**2 * dim
    rebinned, coverage = rebin_flux(cube * factor, SIZE + 32, PIXEL_ARCSEC / target_scale)
    crop = np.s_[16:-16, 16:-16]
    return rebinned[crop], fftconvolve(rebinned, kernel, mode="same")[crop], coverage[crop]


def rgb_jpeg(flux):
    img = legacy_rgb([flux[i] for i in (2, 1, 0)])[::-1].copy()
    with io.BytesIO() as saved:
        Image.fromarray(img).save(saved, format="JPEG", quality=90)
        saved.seek(0)
        return np.array(Image.open(saved))


def tokens(images):
    pixels = torch.from_numpy(np.stack(images)).to(dtype=torch.float32).div_(255)
    raster = rearrange(pixels, "b (h p1) (w p2) c -> b (h w) (p1 p2 c)", p1=PATCH, p2=PATCH)
    std, mean = torch.std_mean(raster, dim=-1, correction=1, keepdim=True)
    return ((raster - mean) / (std + 1e-8))[:, spiral_indices(SIZE//PATCH)]


@torch.inference_mode()
def embed(model, t, keep_layers=False):
    result = []
    for chunk in t.split(32):
        pos = torch.arange(chunk.shape[1])
        hidden = model.transformer.drop(model.transformer.wte(chunk) + model.transformer.wpe(pos)[None])
        layers = [hidden.mean(dim=1)]
        for block in model.transformer.h:
            hidden = block(hidden)
            layers.append(hidden.mean(dim=1))
        result.append(torch.stack(layers, dim=1) if keep_layers else layers[-1])
    return torch.cat(result).numpy()


def run(root, model_size, threads):
    torch.set_num_threads(threads)
    base = root / "phase2"
    work = base if model_size == "1m" else base / f"astropt-{model_size}"
    work.mkdir(parents=True, exist_ok=True)
    sources = base / "sources"
    weight_path = sources / f"astropt-{model_size}-030000.pt"
    trained, random, iteration, model_args = load_model(sources, weight_path, model_size == "1m")
    dr8 = np.load(base / "dr8_calibration.npz", allow_pickle=False)
    psf = [dr8[f"psf_{band}"] for band in BANDS]
    calibration = json.loads((base / "dr8_calibration.json").read_text())
    pix = np.arange(-15, 16)
    radius2 = pix[:, None]**2 + pix[None, :]**2
    map_psf = []
    for band in BANDS:
        sigma = calibration["bands"][band]["docs_fwhm_arcsec"] / (2.354820045 * PIXEL_ARCSEC)
        kernel = np.exp(-radius2 / (2 * sigma**2))
        map_psf.append(kernel / kernel.sum())
    sky = np.stack([dr8[f"noise_{band}"] for band in BANDS], axis=1)
    dataset = GalaxyDataset(root, "pilot")
    gen = np.random.default_rng(SEED)
    result, draws, rgb_rows, context = {}, [], [], []
    arms = ("ideal", "psf", "realistic", "frozen", "fixed_geometry", "random_realistic", "map_psf_realistic", "map_psf_frozen")
    values = {arm: [] for arm in arms if arm != "random_realistic" or random is not None}
    last_layers = []
    for tid in dataset.trajectory_ids("TNG50-1"):
        track = dataset.get_trajectory(tid)
        history = {row["snapshot"]: row for row in track["history"]}
        z_end = history[91]["redshift"]
        frozen = dataset.get_image(tid, 91, representation="controlled")
        for snap in track["requested_snapshots"]:
            images = dataset.get_image(tid, snap, representation="controlled")
            if images is None:
                print(f"Missing {tid}/{snap}")
                continue
            row = history[snap]
            z = row["redshift"]
            fresh = [render(images[f"hsc_{b}"], z, z, k) for b, k in zip(BANDS, psf, strict=True)]
            changed = [render(frozen[f"hsc_{b}"], z_end, z, k) for b, k in zip(BANDS, psf, strict=True)]
            # Same angular sampling at the final redshift, retaining each epoch's measured
            # observer-band luminosity as adjusted by the same simple dimming law.
            fixed = [render(images[f"hsc_{b}"], z, z_end, k) for b, k in zip(BANDS, psf, strict=True)]
            ideal = np.stack([i[0] for i in fresh])
            blurred = np.stack([i[1] for i in fresh])
            held = np.stack([i[1] for i in changed])
            geometry = np.stack([i[1] for i in fixed])
            if snap == 91:
                np.testing.assert_array_equal(blurred, held)
                np.testing.assert_array_equal(blurred, geometry)
            picked = gen.choice(len(sky), size=N_NOISE, replace=False)
            draws.append(picked)
            clean_rgb = [rgb_jpeg(image) for image in (ideal, blurred)]
            observations = [rgb_jpeg(blurred + sky[tile]) for tile in picked]
            controls = [rgb_jpeg(held + sky[tile]) for tile in picked]
            fixed_rgb = [rgb_jpeg(geometry + sky[tile]) for tile in picked]
            paired = [*controls, *fixed_rgb] if model_size == "1m" or snap != 91 else []
            token = tokens([*clean_rgb, *observations, *paired])
            pooled = embed(trained, token, keep_layers=True)
            if not result:
                with torch.inference_mode():
                    reference = trained.generate_embeddings(token)
                np.testing.assert_allclose(pooled[:, -1], reference.numpy(), rtol=1e-5, atol=2e-5)
                result["embeddings_match_upstream"] = True
            values["ideal"].append(pooled[0, -1])
            values["psf"].append(pooled[1, -1])
            values["realistic"].append(pooled[2:2+N_NOISE, -1])
            if model_size != "1m" and snap == 91:
                values["frozen"].append(values["realistic"][-1])
                values["fixed_geometry"].append(values["realistic"][-1])
            else:
                values["frozen"].append(pooled[2+N_NOISE:2+2*N_NOISE, -1])
                values["fixed_geometry"].append(pooled[2+2*N_NOISE:, -1])
            if random is not None:
                values["random_realistic"].append(embed(random, token[2:2+N_NOISE]))
            broad_actual = np.stack([render(images[f"hsc_{b}"], z, z, k)[1]
                                     for b, k in zip(BANDS, map_psf, strict=True)])
            broad_frozen = np.stack([render(frozen[f"hsc_{b}"], z_end, z, k)[1]
                                     for b, k in zip(BANDS, map_psf, strict=True)])
            alternate = tokens([rgb_jpeg(cube + sky[tile])
                                for cube in ((broad_actual,) if model_size != "1m" and snap == 91 else (broad_actual, broad_frozen))
                                for tile in picked])
            pooled_alt = embed(trained, alternate)
            values["map_psf_realistic"].append(pooled_alt[:N_NOISE])
            values["map_psf_frozen"].append(pooled_alt[:N_NOISE] if model_size != "1m" and snap == 91 else pooled_alt[N_NOISE:])
            last_layers.append(pooled[2:2+N_NOISE])
            rgb_rows.append([clean_rgb[0], clean_rgb[1], observations[0], controls[0]])
            context.append({key: row[key] for key in ("trajectory_id","snapshot","redshift",
                            "cosmic_time_gyr","stellar_mass_msun","ssfr_yr_inv","TreeID")}
                           | {"frame_fraction": float(fresh[0][2].mean())})
        print(f"Embedded {tid}", flush=True)
    table(work / "epochs.parquet", context)
    save_arrays(work / "embeddings.npz", {key: np.stack(value) for key, value in values.items()}
                | {"realistic_layers": np.stack(last_layers), "noise_tile": np.stack(draws)})
    save_arrays(work / "preview_rgb.npz", {"panels": np.stack(rgb_rows)})
    write_json(work / "run_settings.json", result | dict(
        checkpoint_sha256=sha256(weight_path), model_label=f"AstroPT-{model_size.upper()}",
        upstream_source_sha256=sha256(sources / "astropt-v1/model.py"),
        checkpoint_iter=iteration, checkpoint_args=model_args, cpu_threads=threads,
        parameter_count=sum(p.numel() for p in trained.parameters()), seed=SEED,
        noise_realizations=N_NOISE, pixel_scale_arcsec=PIXEL_ARCSEC, image_pixels=SIZE,
        patch_size=PATCH, jpeg_quality=90, model_sources={
            "checkpoint": f"https://huggingface.co/Smith42/astroPT/tree/{HF_REVISION}/models/fully_trained/{MODELS[model_size]}",
            "code":"https://github.com/Smith42/astroPT/tree/9b4daa78b27c6c5ded86028837f958eeae1da6c3",
            "legacy_dr8":"https://www.legacysurvey.org/dr8/files/"},
        torch=torch.__version__, numpy=np.__version__))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=Path("data"))
    cli.add_argument("--model", choices=MODELS, default="1m")
    cli.add_argument("--threads", type=int, default=3)
    args = cli.parse_args()
    run(args.root, args.model, args.threads)
