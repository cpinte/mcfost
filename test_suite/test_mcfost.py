import astropy.io.fits as fits
import numpy as np
import subprocess
import pytest
import shutil
import glob
import os
import re

from conftest import ON_CI

_mcfost_bin = "../src/mcfost"

# Get list of models using directory names (filtering out hidden and AppleDouble files)
model_list = [
    d for d in os.listdir("test_data/")
    if not d.startswith(".") and os.path.isdir(os.path.join("test_data", d))
]

# If running on CI, only run some of the tests
#if ON_CI:
#    model_list = ["ref3.0","ref4.1_multi","debris","discF_00500"]

#model_list = ["ref3.0"]#,"debris","discF_00500"]

wl_list = ["1.0","10","100","1000"]
wl_list_pola = ["1.0","1000"]
wl_list_contrib = ["1.0","100","1000"]


# flag to skip the calculations and set-up the thresholds in a easy way
compute_models = True

# change this to test results downloaded from other machines
test_dir = "."

if test_dir != ".":
    compute_models = False

def mcfost(filename,opt=""):
    cmd = _mcfost_bin+" "+filename+" "+opt
    result = subprocess.call(cmd.split())

def clean_results(model_name):
    cmd = ["rm","-rf",model_name," *.tmp"]
    result = subprocess.call(cmd)

def all_almost_equal(x,y,threshold=0.01):
    # test if all the values of two arrays are almost equal
    return (abs((x-y)) < threshold * x).all()

def output_file(name):
    # Images and line cubes (RT, MC, lines) are written as .fits by default, as .fits.gz with
    # -gzip (and in reference data computed before): returns the one that exists
    if name.endswith(".fits.gz") and not os.path.isfile(name) and os.path.isfile(name[:-3]):
        return name[:-3]
    if name.endswith(".fits") and not os.path.isfile(name) and os.path.isfile(name + ".gz"):
        return name + ".gz"
    return name


def MC_similar(x,y,threshold=0.01,mask_threshold=1e-24):
    # test if two arrays have the same at the 75% percentile
    # ignoring values that are very small as they are very noisy

    #mask = (abs(x) < mask_threshold) | (abs(y) < mask_threshold) # Unit: W.m-2 or W.m-2/pixel
    mask = abs(x) < mask_threshold # Unit: W.m-2 or W.m-2/pixel : only using reference for the mask
    x_ma = np.ma.masked_where(mask, x)
    y_ma = np.ma.masked_where(mask, y)

    #return (abs((x_ma-y_ma)/x_ma).mean() < threshold)
    print("MC relative difference is:", np.percentile(abs((x_ma-y_ma)/x_ma).compressed(), 75))
    return ( np.percentile(abs((x_ma-y_ma)/x_ma).compressed(), 75)  < threshold )

def test_mcfost_bin():
    # We first test if the mcfost binary actually exists and runs
    assert os.path.isfile(_mcfost_bin)
    try:
        subprocess.call(_mcfost_bin)
    except OSError as e:
        assert not e.errno == os.errno.ENOENT

@pytest.mark.parametrize("model_name", model_list)
def test_Temperature(model_name):
    if compute_models:
        clean_results(model_name) # removing all previous calculations

        # Run the mcfost model
        filename = "test_data/"+model_name+"/"+model_name+".para"
        if (model_name == "discF_00500"):
            opt=" -phantom test_data/"+model_name+"/"+model_name+" -not_random_Voronoi"
        else:
            opt=""
        mcfost(filename,opt="-mol -root_dir "+model_name+opt)

    # Read the results
    T_name = model_name+"/data_th/Temperature.fits.gz"
    T = fits.getdata(test_dir+"/"+T_name)
    T_ref = fits.getdata("test_data/"+T_name)

    print("Maximum T difference", (abs(T-T_ref)/(T_ref+1e-30)).max())
    print("Mean T difference   ", (abs(T-T_ref)/(T_ref+1e-30)).mean())

    assert MC_similar(T_ref,T,threshold=0.05)

@pytest.mark.parametrize("model_name", model_list)
def test_SED(model_name):
    # Re-use the previous mcfost model

    # Read the results
    SED_name = model_name+"/data_th/sed_rt.fits.gz"
    if (not os.path.isfile(SED_name)):
        pytest.skip("No SED found")
    SED = fits.getdata(test_dir+"/"+SED_name)[0,:,:,:]
    SED_ref = fits.getdata("test_data/"+SED_name)[0,:,:,:]

    if model_name == "ref4.1_multi":
        threshold=0.12
    else:
        threshold=0.1

    print("Maximum SED difference", (abs(SED-SED_ref)/(SED_ref+1e-30)).max())
    print("Mean SED difference   ", (abs(SED-SED_ref)/(SED_ref+1e-30)).mean())

    assert MC_similar(SED_ref,SED,threshold=threshold)

@pytest.mark.parametrize("model_name", model_list)
def test_SED_mc(model_name):
    # Re-use the previous mcfost model
    # Step-2 MC SED: catches step-1 photons leaking into step 2 (lsed_complete)

    # Read the results
    SED_name = model_name+"/data_th/sed_mc.fits.gz"
    if (not os.path.isfile("test_data/"+SED_name)):
        pytest.skip("No reference MC SED found")
    SED = fits.getdata(test_dir+"/"+SED_name)[0,:,:,:]
    SED_ref = fits.getdata("test_data/"+SED_name)[0,:,:,:]

    print("Maximum MC SED difference", (abs(SED-SED_ref)/(SED_ref+1e-30)).max())
    print("Mean MC SED difference   ", (abs(SED-SED_ref)/(SED_ref+1e-30)).mean())

    assert MC_similar(SED_ref,SED,threshold=0.15)

@pytest.mark.parametrize("model_name", model_list)
def test_SED_th(model_name):
    # Re-use the previous mcfost model
    # Step-1 SED must not be written empty (e.g. after hydrostatic iterations)

    SED_name = model_name+"/data_th/.sed_th.fits.gz"
    if (not os.path.isfile(test_dir+"/"+SED_name)):
        pytest.skip("No step-1 SED found")
    SED = fits.getdata(test_dir+"/"+SED_name)

    assert np.isfinite(SED).all()
    assert SED.max() > 0.0

@pytest.mark.parametrize("model_name", model_list)
def test_SED_contrib(model_name):
    # Re-use the previous mcfost model

    # Read the results
    SED_name = model_name+"/data_th/sed_rt.fits.gz"
    if (not os.path.isfile(SED_name)):
        pytest.skip("No SED found")
    SED = fits.getdata(test_dir+"/"+SED_name)[1:,:,:,:]
    SED_ref = fits.getdata("test_data/"+SED_name)[1:,:,:,:]

    print("Maximum SED difference", (abs(SED-SED_ref)/(SED_ref+1e-30)).max())
    print("Mean SED difference   ", (abs(SED-SED_ref)/(SED_ref+1e-30)).mean())

    assert MC_similar(SED_ref,SED,threshold=0.15)

@pytest.mark.parametrize("model_name", model_list)
def test_mol_map(model_name):
    # Re-use the previous mcfost model

    # Read the results
    image_name = model_name+"/data_CO/lines.fits.gz"
    image = fits.getdata(output_file(test_dir+"/"+image_name))
    image_ref = fits.getdata(output_file("test_data/"+image_name))

    print("Maximum mol map difference", (abs(image-image_ref)/(image_ref+1e-30)).max())
    print("Mean mol map difference   ", (abs(image-image_ref)/(image_ref+1e-30)).mean())

    assert MC_similar(image_ref,image,threshold=0.1)


@pytest.mark.parametrize("model_name", model_list)
@pytest.mark.parametrize("wl", wl_list)
def test_image(model_name, wl):

    if ON_CI:
        if (model_name == "discF_00500"):
            # This requires too much memory on CI
            pytest.skip("Skipping images on phantom dump on CI")

    if compute_models:
        # Run the mcfost model
        filename = "test_data/"+model_name+"/"+model_name+".para"
        if (model_name == "discF_00500"):
            opt=" -phantom test_data/"+model_name+"/"+model_name+" -not_random_Voronoi"
        else:
            opt=""
        mcfost(filename,opt="-img "+wl+" -root_dir "+model_name+opt)

    # Read the results
    image_name = model_name+"/data_"+wl+"/RT.fits.gz"

    hdr = fits.getheader(output_file("test_data/"+image_name))
    n_incl = hdr['NAXIS3']

    threshold=0.1
    if (model_name == "ref3.0") and (wl == "100"): # weird difference on linux, ifort, openmp=no, release=no
        threshold=0.11

    if (model_name == "ref4.1_multi") and (wl == "1.0"): # weird difference on linux, ifort, openmp=yes, release=no
        threshold=0.11

    if (model_name == "ref4.1_nLTE") and (wl == "100"):
        threshold=0.13

    if (model_name == "ref4.1_nLTE") and (wl == "10"):
        threshold=0.12

    # We just keep intensity
    for i in range(n_incl):
        image = np.nan_to_num(fits.getdata(output_file(test_dir+"/"+image_name)))
        image_ref = fits.getdata(output_file("test_data/"+image_name))

        print(model_name, " wl=", wl)
        print("-- i=", i)
        print(image.shape)
        print(image_ref.shape)

        image = image[0,:,i,:,:]
        image_ref = image_ref[0,:,i,:,:]

        print("Min ref", image_ref.min(), image_ref.max())
        print("Min    ", image.min(), image.max())

        print("Maximum image difference", i, (abs(image-image_ref)/(image_ref+1e-30)).max())
        print("Mean image difference   ", i, (abs(image-image_ref)/(image_ref+1e-30)).mean())

        print("Threshold=", threshold)
        print("MC similar", MC_similar(image_ref,image,threshold=threshold))
        print("-------------")

    image = fits.getdata(output_file(test_dir+"/"+image_name))
    image_ref = fits.getdata(output_file("test_data/"+image_name))

    image = image[0,:,:,:,:]
    image_ref = image_ref[0,:,:,:,:]

    assert MC_similar(image_ref,image,threshold=threshold)


@pytest.mark.parametrize("model_name", model_list)
@pytest.mark.parametrize("wl", wl_list_pola)
def test_pola(model_name, wl):
    # Re-use previous calculation

    if ON_CI:
        if (model_name == "discF_00500"):
            # This requires too much memory on CI
            pytest.skip("Skipping images on phantom dump on CI")

    if (model_name == "ref4.1_multi"):
        pytest.skip("Skipping pola for ref4.1_multi for now")

    # Read the results
    image_name = model_name+"/data_"+wl+"/RT.fits.gz"
    image = fits.getdata(output_file(test_dir+"/"+image_name))
    if ((image.shape[0] != 4) & (image.shape[0] != 8)):
        pytest.skip("No polarisation found")
    image_ref = fits.getdata(output_file("test_data/"+image_name))

    # We just keep Stokes Q, U
    image = image[[1,2],:,:,:,:]
    image_ref = image_ref[[1,2],:,:,:,:]

    print("Maximum pola difference", (abs(image-image_ref)/(image_ref+1e-36)).max())
    print("Mean pola difference   ", (abs(image-image_ref)/(image_ref+1e-36)).mean())

    if model_name == "debris":
        mask_threshold = 1e-32
    elif model_name == "ref4.1_PAH":
        mask_threshold = 1e-28
    elif model_name == "ref4.1_hydrostatic":
        mask_threshold = 1e-28
    else:
        mask_threshold = 1e-21

    threshold=0.1
    if (model_name == "ref4.1_nLTE") and (wl == "1000"):
        threshold=0.18

    assert MC_similar(image_ref,image,threshold=threshold,mask_threshold=mask_threshold)

@pytest.mark.parametrize("model_name", model_list)
@pytest.mark.parametrize("wl", wl_list_contrib)
def test_contrib(model_name, wl):
    # Re-use previous calculation

    if ON_CI:
        if (model_name == "discF_00500"):
            # This requires too much memory on CI
            pytest.skip("Skipping images on phantom dump on CI")

    if (model_name == "ref4.1_multi") and (wl == "1.0"):
        pytest.skip("Skipping contrib at 1.0 for ref4.1_multi for now")

    # Read the results
    image_name = model_name+"/data_"+wl+"/RT.fits.gz"
    image = fits.getdata(output_file(test_dir+"/"+image_name))
    if ((image.shape[0] != 5) & (image.shape[0] != 8)):
        pytest.skip("No contrib found")
    image_ref = fits.getdata(output_file("test_data/"+image_name))

    # We just keep separate contributions
    image = image[[4,5,6,7],:,:,:,:]
    image_ref = image_ref[[4,5,6,7],:,:,:,:]

    print("Maximum contrib difference", (abs(image-image_ref)/(image_ref+1e-30)).max())
    print("Mean contrib difference   ", (abs(image-image_ref)/(image_ref+1e-30)).mean())

    if model_name == "ref4.1_multi":
        mask_threshold=1e-19
    elif (model_name == "ref4.1_PAH"):
        mask_threshold=1e-22
    else:
        mask_threshold=1e-23

    threshold=0.1
    if (model_name == "ref3.0") and (wl == "100"): # weird difference on linux, ifort, openmp=no, release=no
        threshold=0.11

    if (model_name == "ref4.1_nLTE") and (wl == "100"):
        threshold=0.13

    assert MC_similar(image_ref,image,threshold=threshold,mask_threshold=mask_threshold)


def test_prodimo():
    # ProDiMo mode must run through step 2 (xN_abs is owned by setup_ProDiMo)
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref3.0_prodimo"
    clean_results(root_dir)
    filename = "test_data/ref3.0/ref3.0.para"
    result = subprocess.call((_mcfost_bin+" "+filename+" -prodimo -root_dir "+root_dir).split())
    assert result == 0
    assert len(glob.glob(root_dir+"/data_ProDiMo*/forProDiMo.fits.gz")) > 0


def test_hydrostatic_restart():
    # Restarting a hydrostatic model past n_iter_physics must still produce a
    # temperature and step-1 SED, instead of writing empty arrays
    if not compute_models:
        pytest.skip("Only run when computing models")
    model_name = "ref4.1_hydrostatic"
    if (not os.path.isfile(model_name+"/data_th/Temperature_iter0001.fits.gz")):
        pytest.skip("No hydrostatic run to restart from")
    root_dir = model_name+"_restart"
    clean_results(root_dir)
    shutil.copytree(model_name, root_dir)
    filename = "test_data/"+model_name+"/"+model_name+".para"
    result = subprocess.call((_mcfost_bin+" "+filename+" -n_iter_physics 1 -root_dir "+root_dir).split())
    assert result == 0

    SED = fits.getdata(root_dir+"/data_th/.sed_th.fits.gz")
    assert SED.max() > 0.0

    T = fits.getdata(root_dir+"/data_th/Temperature.fits.gz")
    T_ref = fits.getdata("test_data/"+model_name+"/data_th/Temperature.fits.gz")
    assert MC_similar(T_ref,T,threshold=0.05)


def test_mol_spectrum_circular_pixels():
    # Molecular spectrum with circular pixels (1x1 map, RT_line_method = 1) and a
    # symmetric image: same spectrum with 1 thread and with all threads (F5), and
    # symmetric in velocity. The symmetrisation used to write outside the spectrum
    # array (old velocity indexing), giving garbage fluxes and crashes.
    # Same spectrum as the sum of the reference 101x101 map within 3 % (1.5 % in January
    # 2027): the rays were shifted by half the map diagonal, missing the disc (star only).
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref3.0_mol_spectrum"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/spectrum.para"
    make_para("test_data/ref3.0/ref3.0.para", para, {"grid (nx,ny)": set_first_value("1 1")})

    spectra = []
    for threads, run_dir in [(1, root_dir+"/t1"), (None, root_dir+"/tN")]:
        # temperature of the reference model
        os.makedirs(run_dir+"/data_th")
        shutil.copy("test_data/ref3.0/data_th/Temperature.fits.gz", run_dir+"/data_th")
        run_mcfost(para, run_dir, "-mol -no_T", threads=threads)
        spectra.append(fits.getdata(output_file(run_dir+"/data_CO/lines.fits.gz")).astype(float))

    s1, sN = spectra
    assert np.all(np.isfinite(s1)) and np.all(s1 > 0)
    # the stellar flux is computed with random rays: small differences between thread counts
    assert np.abs(sN - s1).max() < 1e-3 * s1.max()
    # axes (azimuth, inclination, transition, velocity, y, x): symmetric in velocity
    assert np.allclose(s1, np.flip(s1, axis=3), rtol=1e-5)
    ref = fits.getdata(output_file(test_dir+"/test_data/ref3.0/data_CO/lines.fits.gz")).astype(float).sum(axis=(-2,-1))
    s1 = s1.sum(axis=(-2,-1))
    print("circular pixels / map, integrated line:", s1.sum(axis=-1) / ref.sum(axis=-1))
    assert np.all(abs(s1.sum(axis=-1) / ref.sum(axis=-1) - 1) < 0.03), "spectrum differs from the map"
    assert np.all(abs(s1 - ref).max(axis=-1) < 0.03 * ref.max(axis=-1)), "spectrum differs from the map"


def test_mol_map_zoom():
    # Line maps with the same pixel size: 100x100 map, 50x50 map with -zoom 2 and 100x60 map.
    # The zoomed and rectangular maps are the central parts of the full map (same rays, no
    # Monte Carlo dust-scattered continuum): identical, except the 4 star pixels (stellar flux
    # from random rays: ~2e-5 of the channel peak).
    # The corner of the line maps ignored the zoom and the grid shape: the disc was off-centre
    # (by a quarter of the map with -zoom 2) while the star was centred.
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref3.0_mol_zoom"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    maps = {}
    for name, grid, opt in [("full", "100 100", ""), ("zoom", "50 50", " -zoom 2"), ("rect", "100 60", "")]:
        para = root_dir+"/"+name+".para"
        make_para("test_data/ref3.0/ref3.0.para", para,
                  {"grid (nx,ny)": set_first_values(grid),
                   "RT: imin, imax, n_incl": set_first_values("45. 45. 1")})
        run_dir = root_dir+"/"+name
        os.makedirs(run_dir+"/data_th")
        shutil.copy("test_data/ref3.0/data_th/Temperature.fits.gz", run_dir+"/data_th")
        run_mcfost(para, run_dir, "-mol -no_T -no_mol_subpixels -no_mol_dust_scatt"+opt)
        # axes (azimuth, inclination, transition, velocity, y, x)
        maps[name] = fits.getdata(output_file(run_dir+"/data_CO/lines.fits.gz")).astype(float)
    full = maps["full"]
    for name, sub in [("zoom", full[..., 25:75, 25:75]), ("rect", full[..., 20:80, :])]:
        assert maps[name].shape == sub.shape
        diff = np.abs(maps[name] - sub) / sub.max(axis=(-2,-1), keepdims=True)
        ny, nx = diff.shape[-2:]
        star = (slice(None),) * (diff.ndim - 2) + (slice(ny//2-1, ny//2+1), slice(nx//2-1, nx//2+1))
        err_star = diff[star].max()
        diff[star] = 0.0
        print(f"{name}: max difference / channel peak = {diff.max():.2e} (star pixels: {err_star:.2e})")
        assert diff.max() < 1e-6, f"{name} map differs from the central part of the full map"
        assert err_star < 1e-3, f"{name}: star pixels differ from the full map"


def test_mol_tau_surface():
    # Molecular tau = 1 surface map (-tau_surface) with several inclinations: every
    # inclination has surface pixels and the map is identical with 1 thread and with all
    # threads. The map used to be reset inside the parallel region at each inclination
    # (earlier inclinations erased, race between threads, F6), and was kept with the
    # 1x1 pixel dimensions of the dust SED ray tracing (out-of-bounds writes).
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref3.0_mol_tau_surface"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/tau_surface.para"
    make_para("test_data/ref3.0/ref3.0.para", para, {"grid (nx,ny)": set_first_values("21 21")})

    maps = []
    for threads, run_dir in [(1, root_dir+"/t1"), (None, root_dir+"/tN")]:
        # temperature of the reference model
        os.makedirs(run_dir+"/data_th")
        shutil.copy("test_data/ref3.0/data_th/Temperature.fits.gz", run_dir+"/data_th")
        run_mcfost(para, run_dir, "-mol -no_T -tau_surface 1", threads=threads)
        maps.append(fits.getdata(run_dir+"/data_CO/tau=1_surface.fits.gz"))

    # axes (x y z, azimuth, inclination, y, x)
    for i in range(maps[0].shape[2]):
        assert (maps[0][:,0,i] != 0).any(), f"inclination {i}: empty tau = 1 surface"
    assert np.array_equal(maps[0], maps[1])


def test_mol_nlte():
    # Molecular NLTE populations (ref3.0 with LTE = F on a coarse grid, without the
    # accurate-population step): each step of the iterations converges in a few
    # iterations. The convergence criterion used to keep the maximum of all previous
    # iterations (maxdiff reset inside the parallel region with a max reduction, F1) and
    # never converged. The dust opacity in J_mol_loc was read out of bounds (F14): only
    # detected by a bounds-checked build.
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref3.0_mol_nlte"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/nlte.para"
    make_para("test_data/ref3.0/ref3.0.para", para,
              {"n_rad (log distribution)": set_first_values("20 10 1 4"),
               "lpop, laccurate_pop, LTE": set_first_values("T F F")})

    stdout = run_mcfost(para, root_dir, "-mol", timeout=300)

    # "Step i Iteration n" ... "Relative difference = x" ... "Threshold = y"
    steps = {}
    for line in stdout.splitlines():
        words = line.split()
        if line.startswith(" Step") and "Iteration" in line:
            step, iteration = int(words[1]), int(words[3])
        elif "Relative difference" in line:
            diff = float(words[-1])
        elif "Threshold" in line:
            steps[step] = (iteration, diff, float(words[-1]))
    assert sorted(steps) == [1, 2]
    for step, (n_iter, diff, threshold) in steps.items():
        assert n_iter <= 10, f"step {step}: {n_iter} iterations"
        assert diff < threshold, f"step {step}: relative difference {diff}"

    lines = fits.getdata(output_file(root_dir+"/data_CO/lines.fits.gz"))
    assert np.all(np.isfinite(lines)) and lines.max() > 0


def lamda_with_partners(src, dst, partners, T_max=None, T_extra=None):
    # Writes a copy of the LAMDA file src with the rates of its first collision partner
    # given to the partners [(LAMDA id, factor on the rates[, number of transitions kept]), ...]
    # T_max: only the temperatures <= T_max are kept; T_extra: extra temperature column,
    # with the rates of the last temperature
    lines = open(src, encoding="latin-1").read().splitlines()
    i0 = lines.index("!NUMBER OF COLL PARTNERS")
    b0 = i0 + 2
    b1 = lines.index("!COLLISIONS BETWEEN", b0 + 1)
    block = lines[b0:b1]
    k = block.index("!TRANS + UP + LOW + COLLRATES(cm^3 s^-1)")
    it = block.index("!COLL TEMPS")
    temps = [float(t) for t in block[it+1].split()]
    keep = [i for i, t in enumerate(temps) if T_max is None or t <= T_max]
    new_temps = [temps[i] for i in keep] + ([T_extra] if T_extra else [])
    out = lines[:i0+1] + [str(len(partners))]
    for partner in partners:
        pid, factor = partner[:2]
        b = list(block)
        if len(partner) > 2:   # first transitions only
            b = b[:k+1+partner[2]]
            b[b.index("!NUMBER OF COLL TRANS")+1] = str(partner[2])
        b[1] = "%d test partner" % pid
        b[it-1] = str(len(new_temps))
        b[it+1] = " ".join("%.1f" % t for t in new_temps)
        for j in range(k + 1, len(b)):
            w = b[j].split()
            r = [float(w[3+i]) * factor for i in keep]
            r += [r[-1]] if T_extra else []
            b[j] = " ".join(w[:3] + ["%.7e" % v for v in r])
        out += b
    open(dst, "w").write("\n".join(out) + "\n")


def test_collision_partners():
    # NLTE collision rates per partner (LAMDA ids): every partner used to be given the full
    # gas density, i.e. k_pH2 + k_oH2 instead of f_p k_pH2 + f_o k_oH2 for files with para-
    # and ortho-H2. The same rates k given to (i) H2, (ii) p-H2 and o-H2, (iii) He with k / x_He
    # (n_He = x_He n_H2), (iv) H2 and electrons (no density: ignored) must give the same
    # populations. A file with electrons only stops in NLTE. (v) electrons with 10 transitions
    # then H2: the rate arrays used to be sized from the first partner (+ 50 transitions).
    # Above the highest tabulated temperature, the rates are kept constant (they were linearly
    # extrapolated, and became negative for some molecules): rates tabulated up to 100 K must
    # give the same populations as the same table with an extra column at 1e5 K repeating the
    # 100 K rates
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "collision_partners"
    clean_results(root_dir)
    os.makedirs(root_dir)
    src = os.path.join(os.environ.get("MCFOST_UTILS", os.path.join("..", "utils")), "Molecules", "co@xpol.dat")
    x_He = (2.3 - 2) / (4 - 2.3)
    cases = {"h2": [(1, 1.0)], "op": [(2, 1.0), (3, 1.0)], "he": [(6, 1 / x_He)],
             "h2e": [(1, 1.0), (4, 1.0)], "e": [(4, 1.0)], "e10h2": [(4, 1.0, 10), (1, 1.0)]}
    tables = {name: dict(partners=p) for name, p in cases.items()}
    tables["cut"] = dict(partners=[(1, 1.0)], T_max=100.0)
    tables["cut_flat"] = dict(partners=[(1, 1.0)], T_max=100.0, T_extra=1.0e5)
    for name, table in tables.items():
        lamda_with_partners(src, root_dir+"/co_"+name+".dat", **table)
        make_para("test_data/ref3.0/ref3.0.para", root_dir+"/"+name+".para",
                  {"n_rad (log distribution)": set_first_values("20 10 1 4"),
                   "lpop, laccurate_pop, LTE": set_first_values("T F F"),
                   "molecular data filename": set_first_value("co_"+name+".dat")})

    run_mcfost("h2.para", "h2", "-mol -no_SED", cwd=root_dir, timeout=300)
    for name in ["op", "he", "h2e", "e10h2", "e", "cut", "cut_flat"]:
        os.makedirs(root_dir+"/"+name+"/data_th")
        shutil.copy(root_dir+"/h2/data_th/Temperature.fits.gz", root_dir+"/"+name+"/data_th")

    result = subprocess.run((os.path.abspath(_mcfost_bin)+" e.para -root_dir e -mol -no_T").split(),
                            capture_output=True, text=True, cwd=root_dir, timeout=300)
    assert result.returncode != 0 and "no collision partner with a known density" in result.stdout

    def pop(name):
        return fits.getdata(root_dir+"/"+name+"/data_CO/populations_step2.fits.gz").astype(float)

    ref = pop("h2")[:7]   # levels up to level_max + 1
    ok = ref > 1e-8 * ref.sum(axis=0)
    for name in ["op", "he", "h2e", "e10h2"]:
        stdout = run_mcfost(name+".para", name, "-mol -no_T", cwd=root_dir, timeout=300)
        if name in ["h2e", "e10h2"]:
            assert "no density for collision partner e-" in stdout
        rel = abs(pop(name)[:7][ok] / ref[ok] - 1)
        assert rel.max() < 1e-5, f"{name}: populations differ from H2 by up to {rel.max()}"

    stdout = run_mcfost("cut.para", "cut", "-mol -no_T", cwd=root_dir, timeout=300)
    assert "kept constant above 100.0 K" in stdout
    run_mcfost("cut_flat.para", "cut_flat", "-mol -no_T", cwd=root_dir, timeout=300)
    cut = pop("cut")[:7]
    rel = abs(pop("cut_flat")[:7][ok] / cut[ok] - 1)
    assert rel.max() < 1e-5, f"rates above the table: populations differ by up to {rel.max()}"
    assert abs(cut[ok] / ref[ok] - 1).max() > 1e-3   # the cut affects the populations


@pytest.mark.parametrize("model_name", ["ref3.0", "ref4.1_multi"])
def test_mol_dust_scattering(model_name):
    # Dust scattered continuum in the line maps (default, -no_mol_dust_scatt to remove it):
    # the continuum of the line cube must match the continuum image computed at the
    # wavelength of each transition (same pixels and inclinations), in total flux
    # outside the central pixels (the line maps only have the star there). Without the
    # scattered light, the line continuum is off by up to 65 % (ref3.0, albedo ~0.9 at mm).
    # ref4.1_multi has nLTE and nRE grains: their thermal emission and absorption must
    # be in the line continuum too.
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = model_name+"_mol_dust_scattering"
    clean_results(root_dir)
    for d in ["scatt", "no_scatt"]:
        os.makedirs(root_dir+"/"+d+"/data_th")
        for f in glob.glob("test_data/"+model_name+"/data_th/Temperature*.fits.gz"):
            shutil.copy(f, root_dir+"/"+d+"/data_th")
    para = "test_data/"+model_name+"/"+model_name+".para"
    # 10 times fewer packets than the parameter files, for the line and image runs alike,
    # and no SED: the serial CI runners otherwise exceed the time limits
    nphot = " -nphot_img 1.28e5"
    run_mcfost(para, root_dir+"/scatt", "-mol -no_T -no_SED"+nphot, timeout=600)
    run_mcfost(para, root_dir+"/no_scatt", "-mol -no_T -no_SED -no_mol_dust_scatt"+nphot, timeout=600)

    lines_file = output_file(root_dir+"/scatt/data_CO/lines.fits.gz")
    freq = fits.getdata(lines_file, 3)
    cont = fits.getdata(lines_file, 1)[0] # (inclination, transition, y, x)
    cont_ns = fits.getdata(output_file(root_dir+"/no_scatt/data_CO/lines.fits.gz"), 1)[0]
    ny, nx = cont.shape[-2:]
    mask = np.ones((ny, nx), bool)
    mask[ny//2-2:ny//2+3, nx//2-2:nx//2+3] = False

    max_dev_ns = 0.0
    for it, nu in enumerate(freq):
        wl = "{:.6f}".format(2.99792458e8 / nu * 1e6)
        run_mcfost(para, root_dir+"/scatt", "-img "+wl+nphot, timeout=600)
        image = fits.getdata(output_file(root_dir+"/scatt/data_"+wl+"/RT.fits.gz"))[0,0] # (inclination, y, x)
        for i in range(image.shape[0]):
            ref = image[i][mask].sum()
            ratio = cont[i,it][mask].sum() / ref
            assert abs(ratio - 1) < 0.02, f"transition {it}, inclination {i}: line / image continuum = {ratio:.4f}"
            max_dev_ns = max(max_dev_ns, abs(cont_ns[i,it][mask].sum() / ref - 1))
    assert max_dev_ns > 0.1, f"no scattered light: maximum deviation {max_dev_ns:.3f}"


def _elliptic_KE(m):
    # complete elliptic integrals K(k) and E(k), m = k^2, by the arithmetic-geometric mean
    a = np.ones_like(m) ; b = np.sqrt(1.0 - m) ; c = np.sqrt(m)
    s = 0.5 * m ; p = 0.5
    for _ in range(40):
        a, b, c = 0.5*(a+b), np.sqrt(a*b), 0.5*(a-b)
        p *= 2.0
        s = s + p * c**2
    K = 0.5*np.pi / a
    return K, K * (1.0 - s)


def test_rotation_curve():
    # -pressure_support and -self_gravity(_thin) on a tapered disc (gamma = 1, Rc = 100 au,
    # H/R = 0.1 at 100 au, flaring 1.25, M_gas = 0.1 Msun around 1 Msun):
    # - pressure: exact derivative of the parametric density with c_s = H Omega_K:
    #   v_P^2 = v_K^2 (H/R)^2 [p + beta - 3 - (2-g)(R/Rc)^(2-g)] + beta v_K^2 (z/R)^2
    # - self-gravity: Veronesi et al. 2024 (Eq. 6) for the thin disc, by quadrature
    #   (vertically extended disc: within a few percent above the midplane)
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "rotation_curve"
    clean_results(root_dir)
    os.makedirs(root_dir)
    para = root_dir+"/taper.para"
    make_para("test_data/ref3.0/ref3.0.para", para,
              {"zone type": set_first_value("2"),
               "Rin, edge, Rout, Rc": set_first_values("1.0 0.0 800. 100."),
               "flaring exponent": set_first_value("1.25"),
               "surface density exponent": set_first_values("-1.0 -1.0"),
               "grid (nx,ny)": set_first_values("11 11"), # small maps: only the velocity field is tested
               "RT: imin, imax, n_incl": set_first_values("0 0 1")})
    for d in ["P", "SG", "SG_thin", "all"]:
        os.makedirs(root_dir+"/"+d+"/data_th")
        shutil.copy("test_data/ref3.0/data_th/Temperature.fits.gz", root_dir+"/"+d+"/data_th")
    run_mcfost(para, root_dir+"/struct", "-disk_struct", timeout=60)
    opts = {"P": "-pressure_support", "SG": "-self_gravity", "SG_thin": "-self_gravity_thin",
            "all": "-pressure_support -self_gravity"}
    rot = {}
    for d, o in opts.items():
        run_mcfost(para, root_dir+"/"+d, "-mol -no_T -no_SED -no_mol_dust_scatt "+o, timeout=300)
        rot[d] = fits.getdata(output_file(root_dir+"/"+d+"/data_CO/rotation.fits.gz")) # (4, nz, n_rad)
        assert np.all(np.isfinite(rot[d]))

    G = 6.67430e-11 ; Msun = 1.98840987e30 ; AU = 1.495978707e11
    grid = fits.getdata(output_file(root_dir+"/struct/data_disk/grid.fits.gz"))
    R = grid[0,0] ; z = grid[1,0]
    rho = fits.getdata(output_file(root_dir+"/struct/data_disk/gas_density.fits.gz"))
    vK2 = G * Msun / (R * AU)
    p, beta, g, Rc = -1.0, 1.25, 1.0, 100.0
    H = 10.0 * (R/100.0)**beta

    # Pressure
    vP2 = vK2 * (H/R)**2 * (p + beta - 3 - (2-g)*(R/Rc)**(2-g)) + beta * vK2 * (z/R)**2
    m = (rho > 1e-30*rho.max()) & (R > 1.2) & (R < 700) & (z/H < 3)
    dev = np.abs(rot["P"][1] - vP2)[m] / vK2[m]
    assert dev.max() < 2e-3, f"pressure term: max |v_P^2 - analytic| / v_K^2 = {dev.max():.2e}"

    # Self-gravity: thin-disc reference (Eq. 6), surface density normalised on the grid
    r = np.geomspace(1.0, 800.0, 200001)
    sigma = (r/Rc)**(-g) * np.exp(-(r/Rc)**(2-g))
    trapezoid = lambda f, x: np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(x))
    sigma *= 0.1 * Msun / trapezoid(2*np.pi * r * sigma, r) / AU**2
    for i in [40, 60, 75, 85, 95]:
        for j in range(R.shape[0]):
            if not (0.1 < z[j,i]/R[j,i] < 0.4) or (j % 10):
                continue
            Rx, zx = R[j,i], z[j,i]
            m2 = 4*Rx*r / ((Rx+r)**2 + zx**2)
            K, E = _elliptic_KE(m2)
            f = (K - (r**2 - Rx**2 + zx**2) / ((r-Rx)**2 + zx**2) * E) * 2*r / np.sqrt((Rx+r)**2 + zx**2) * sigma
            ref = G * trapezoid(f, r) * AU
            thin = rot["SG_thin"][2][j,i] ; ext = rot["SG"][2][j,i]
            assert abs(thin/ref - 1) < 0.01, f"R={Rx:.1f} z/R={zx/Rx:.2f}: thin / reference = {thin/ref:.4f}"
            assert abs(ext/ref - 1) < 0.03, f"R={Rx:.1f} z/R={zx/Rx:.2f}: extended / reference = {ext/ref:.4f}"

    # The terms add up
    a = rot["all"]
    s = (a[3] > 0)
    assert np.allclose(a[3][s]**2, (a[0] + rot["P"][1] + rot["SG"][2])[s], rtol=1e-5)


def test_radiation_pressure():
    # -radiation_pressure, single 1 um grain size, blackbody star without UV excess:
    # - optically thin disc: the flux is a single beam from the star, |F_lambda| = 4 pi J_lambda,
    #   so |a| = 1/c sum_lambda kappa_pr 4 pi J_lambda Delta_lambda, with kappa_pr = kappa_ext (1 - albedo g)
    #   from the dust properties; the acceleration points away from the star
    # - spherical envelope (tau ~ 18 at 0.1 um): the net radial flux is L / (4 pi r^2) at every radius
    # - optically thick disc (dust mass 0.1): the estimator of the modified random walks. The walks
    #   must run, and the flux of the upper layers must agree with a run without MRW (the MRW itself
    #   changes the radiation field near the inner rim by about 1 %: tolerance 3 %; deeper layers
    #   carry little net flux and scatter by ~6 % between seeds at this number of packets)
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "radiation_pressure"
    clean_results(root_dir)
    os.makedirs(root_dir)
    common = {"compute temperature?": set_first_values("T F"),
              "amin, amax": set_first_values("1.0 1.0 3.5 1"),
              "fUV, slope_fUV": set_first_values("0.0 2.2")}
    para = root_dir+"/thin.para"
    make_para("test_data/ref3.0/ref3.0.para", para, dict(common, **{"dust mass": set_first_values("1.e-12 100.")}))
    run_mcfost(para, root_dir+"/thin", "-dust_prop", timeout=60)
    run_mcfost(para, root_dir+"/thin", "-disk_struct", timeout=60)
    run_mcfost(para, root_dir+"/thin", "-star_bb -radiation_pressure -output_J_step1", timeout=300)

    d = root_dir+"/thin/"
    lam = fits.getdata(d+"data_dust/lambda.fits.gz").astype(float)
    kappa = fits.getdata(d+"data_dust/kappa.fits.gz").astype(float) # cm^2/g
    albedo = fits.getdata(d+"data_dust/albedo.fits.gz").astype(float)
    S11 = fits.getdata(d+"data_dust/phase_function.fits.gz").astype(float).T # (n_lambda, 181)
    theta = np.deg2rad(np.linspace(0.0, 180.0, S11.shape[1]))
    trapezoid = lambda f, x: np.sum(0.5 * (f[...,1:] + f[...,:-1]) * np.diff(x), axis=-1)
    g = trapezoid(S11 * np.cos(theta) * np.sin(theta), theta) / trapezoid(S11 * np.sin(theta), theta)
    kappa_pr = kappa * (1.0 - albedo * g) * 0.1 # m^2/kg
    r = lam[1] / lam[0] ; dlnl = np.sqrt(r) - 1.0/np.sqrt(r) # default logarithmic grid
    J = fits.getdata(d+"data_th/J_step1.fits.gz").astype(float) # lambda 4 pi J_lambda
    pred = np.tensordot(kappa_pr * dlnl, J, axes=(0,0)) / 299792458.0
    rp = fits.open(d+"data_th/radiation_pressure.fits")
    a = rp[0].data[:,0].astype(float) # (3: R, phi, z, nz, n_rad)
    amag = np.sqrt((a**2).sum(axis=0))
    m = pred > 0
    ratio = amag[m] / pred[m]
    assert abs(np.median(ratio) - 1) < 2e-3 and ratio.min() > 0.99 and ratio.max() < 1.01, \
        f"optically thin: |a| / prediction from J: median {np.median(ratio):.4f}, range {ratio.min():.4f} {ratio.max():.4f}"
    grid = fits.getdata(d+"data_disk/grid.fits.gz")[:,0]
    R, z = grid[0], grid[1] ; dist = np.sqrt(R**2 + z**2)
    cos_angle = (a[0]*R + a[2]*z) / (amag * dist)
    assert cos_angle.min() > np.cos(np.deg2rad(0.2)), "optically thin: acceleration not pointing away from the star"
    assert rp[2].data.sum() == 0

    para = root_dir+"/envelope.para"
    make_para("test_data/ref3.0/ref3.0.para", para, dict(common, **{
        "1 = cylindrical": set_first_value("2"),
        "zone type": set_first_value("3"),
        "dust mass": set_first_values("1.e-5 100."),
        "surface density exponent": set_first_values("-1.5 0.0")}))
    run_mcfost(para, root_dir+"/envelope", "-disk_struct", timeout=60)
    run_mcfost(para, root_dir+"/envelope", "-star_bb -radiation_pressure", timeout=300)
    d = root_dir+"/envelope/"
    grid = fits.getdata(d+"data_disk/grid.fits.gz")[:,0]
    R, z = grid[0], grid[1] ; dist = np.sqrt(R**2 + z**2)
    F = fits.open(d+"data_th/radiation_pressure.fits")[3].data.astype(float) # (3, n_theta, n_rad)
    F_r = (F[0]*R + F[2]*z) / dist
    sigma = 5.670374419e-8 ; Rsun = 6.957e8 ; AU = 1.495978707e11
    L = 4*np.pi * (2.0*Rsun)**2 * sigma * 4000.0**4
    ratio = F_r / (L / (4*np.pi * (dist*AU)**2))
    # first radial cell excluded: negative step-1 radiation field in the innermost cell of the
    # spherical grid (to be fixed separately)
    mean = ratio[:,1:].mean(axis=0)
    assert np.all(np.abs(mean - 1) < 0.01), f"envelope: net radial flux / (L / 4 pi r^2) in {mean.min():.4f} - {mean.max():.4f}"

    para = root_dir+"/thick.para"
    make_para("test_data/ref3.0/ref3.0.para", para, dict(common, **{
        "dust mass": set_first_values("1.e-1 100."),
        "nbr_photons_eq_th": set_first_value("1.28e5")}))
    run_mcfost(para, root_dir+"/thick", "-disk_struct", timeout=60)
    stdout = run_mcfost(para, root_dir+"/thick", "-star_bb -radiation_pressure", timeout=300)
    walks = re.search(r"MRW: *(\d+) walks", stdout)
    assert walks is not None and int(walks.group(1)) > 0, "thick disc: no MRW walk"
    run_mcfost(para, root_dir+"/thick_no_mrw", "-star_bb -radiation_pressure -no_mrw", timeout=300)
    grid = fits.getdata(root_dir+"/thick/data_disk/grid.fits.gz")[:,0]
    R, z = grid[0], grid[1] ; dist = np.sqrt(R**2 + z**2)
    F = {d: fits.open(root_dir+"/"+d+"/data_th/radiation_pressure.fits")[3].data.astype(float)
         for d in ["thick", "thick_no_mrw"]}
    F_r = {d: (F[d][0]*R + F[d][2]*z) / dist for d in F}
    # attenuation of the flux, relative to the unattenuated upper layers
    att = np.sqrt((F["thick_no_mrw"]**2).sum(axis=0)) * dist**2
    att /= np.percentile(att, 99.5)
    sel = (att >= 0.3) & (att < 3)
    ratio = F_r["thick"][sel].sum() / F_r["thick_no_mrw"][sel].sum()
    assert abs(ratio - 1) < 0.03, f"thick disc, attenuation 0.3-3: net radial flux MRW / no MRW = {ratio:.4f}"


def test_pressure_broadening():
    # -pressure_broadening on a dense (gas x 1000), optically thin (CO abundance 1e-15),
    # dust-free version of ref3.0, seen face-on (no projected rotation), CO J=1-0 and 3-2:
    # - Voigt parameter a = Gamma_v / Delta_v (max printed) recomputed from the disc structure
    #   (a up to ~2.5: both the first-order and the exact profiles are used)
    # - line wings (10-75 km/s, >> Doppler width): spectrum = sum over cells of
    #   emission x Gamma / (pi (v^2 + Gamma^2)) (1 + 3 Delta^2 / (2 v^2)), in LTE.
    #   normalised with the Gaussian spectrum (option off). The spectral shape is tested to 1%,
    #   the level to 3% (0.997-0.999 with pixels of 1.2 au and the sub-pixels around the inner
    #   rim only, -no_mol_subpixels, January 2027; 1.000-1.001 with the default flux criterion,
    #   but 7x slower). With 2.3 au pixels, the inner disc, which dominates the wings, is
    #   under-resolved: shape 1.6-5 % off, also with the flux criterion (1 % of the peak channel,
    #   the wings are far below it)
    # Same tests with -pressure_broadening_lamda: Gamma_nu = sum of the LAMDA inelastic rates out
    # of both levels / (4 pi) (p-H2 and o-H2 of co@xpol.dat, thermal ortho/para ratio), plus the
    # HITRAN He term (no He in co@xpol.dat); and with a file with He rates (p-H2 rates of co@xpol.dat
    # given to p-H2 and He): maximum a, no HITRAN He term
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "pressure_broadening"
    clean_results(root_dir)
    os.makedirs(root_dir)
    make_para("test_data/ref3.0/ref3.0.para", root_dir+"/pb.para",
              {"dust mass,  gas-to-dust": set_first_values("1.e-9 1.e11"),
               "vmax (km.s^-1), n_speed": set_first_values("100.0 50"),
               "grid (nx,ny), size": set_first_values("601 601"),
               "cst molecule abundance": set_first_values("T 1.e-15"),
               "RT: imin, imax, n_incl": set_first_values("0 0.0 1")})
    # HITRAN (Gordon et al. 2022) line-shape parameters for CO J=1-0 and 3-2
    lines = {115.2712018: (0.0755, 0.66, 0.0490, 0.51), 345.7960004: (0.0703, 0.66, 0.0467, 0.51)}
    with open(root_dir+"/pressure_broadening.dat", "w") as f:
        f.write("# freq [GHz] gamma_H2 n_H2 gamma_He n_He\n")
        for nu, p in lines.items():
            f.write("%.7f %.4f %.2f %.4f %.2f\n" % ((nu,) + p))
    utils = os.environ.get("MCFOST_UTILS", os.path.join("..", "utils"))
    lamda_with_partners(os.path.join(utils, "Molecules", "co@xpol.dat"), root_dir+"/co_he.dat", [(2, 1.0), (6, 1.0)])
    make_para(root_dir+"/pb.para", root_dir+"/pb_he.para", {"molecular data filename": set_first_value("co_he.dat")})
    for d in ["off", "on", "lamda", "lamda_he"]:
        os.makedirs(root_dir+"/"+d+"/data_th")
        shutil.copy("test_data/ref3.0/data_th/Temperature.fits.gz", root_dir+"/"+d+"/data_th")
    run_mcfost("pb.para", "struct", "-disk_struct", cwd=root_dir, timeout=60)
    run_mcfost("pb.para", "off", "-mol -no_T -no_SED -no_mol_dust_scatt -no_mol_subpixels", cwd=root_dir, timeout=300)
    stdout = {}
    stdout["on"] = run_mcfost("pb.para", "on", "-mol -no_T -no_SED -no_mol_dust_scatt -no_mol_subpixels -pressure_broadening",
                              cwd=root_dir, timeout=300)
    stdout["lamda"] = run_mcfost("pb.para", "lamda", "-mol -no_T -no_SED -no_mol_dust_scatt -no_mol_subpixels -pressure_broadening_lamda",
                                 cwd=root_dir, timeout=300)
    stdout["lamda_he"] = run_mcfost("pb_he.para", "lamda_he", "-mol -no_T -no_SED -no_mol_dust_scatt -no_mol_subpixels "
                                    "-pressure_broadening_lamda", cwd=root_dir, timeout=300)
    assert stdout["lamda"].count("He from HITRAN") == 2
    assert stdout["lamda_he"].count("He from the molecular file") == 2

    k = 1.380649e-23 ; c = 2.99792458e8 ; h = 6.62607015e-34 ; atm = 101325.0
    mH = 1.007825032231 * 1.66053906660e-27 ; mu = 2.3 ; B_CO = 57.635968e9
    rho = fits.getdata(root_dir+"/struct/data_disk/gas_density.fits.gz").astype(float) * 1e3 # kg/m^3
    vol = fits.getdata(root_dir+"/struct/data_disk/volume.fits.gz").astype(float)
    T = fits.getdata("test_data/ref3.0/data_th/Temperature.fits.gz").astype(float)
    n = rho / (mu * mH) ; x_He = (mu - 2) / (4 - mu)
    p_H2 = n / (1 + x_He) * k * T / atm ; p_He = x_He * p_H2
    Delta = np.sqrt(2 * k * T / (28 * mH) + 100.0**2) # v_turb = 0.1 km/s
    E = lambda J: h * B_CO * J * (J + 1)
    Z = sum((2*J + 1) * np.exp(-E(J) / (k * T)) for J in range(41)) # all the levels of co@xpol.dat

    # LAMDA: total rate out of the levels J = 0 to 3 [s^-1]
    hck = 1.438776877 # hc/k [cm K]
    opr = np.minimum(3.0, 9.0 * np.exp(-170.6 / T))
    n_H2_cm3 = 1e-6 * n / (1 + x_He)
    n_X = {2: n_H2_cm3 / (1 + opr), 3: n_H2_cm3 * opr / (1 + opr), 6: x_He * n_H2_cm3} # [cm^-3]
    def rates_out(path):
        lamda = read_lamda(path)
        R = np.zeros((4,) + T.shape)
        for pid, temps, transitions in lamda["partners"]:
            assert pid in n_X
            for iu, il, rates in transitions:
                if il > 4:
                    continue
                k_ul = np.where(T < temps[0], rates[0] * np.sqrt(T / temps[0]), np.interp(T, temps, rates)) * n_X[pid]
                k_lu = k_ul * lamda["g"][iu-1] / lamda["g"][il-1] * np.exp(-(lamda["E"][iu-1] - lamda["E"][il-1]) * hck / T)
                if iu <= 4:
                    R[iu-1] += k_ul
                R[il-1] += k_lu
        return R
    R_out = rates_out(os.path.join(utils, "Molecules", "co@xpol.dat"))
    R_out_he = rates_out(root_dir+"/co_he.dat")

    cube = {d: fits.getdata(output_file(root_dir+"/"+d+"/data_CO/lines.fits.gz"))[0,0].astype(float)
            for d in ["off", "on", "lamda"]} # (n_trans, n_v, ny, nx)
    v = np.linspace(-100e3, 100e3, cube["on"].shape[1])
    wing = (np.abs(v) >= 10e3) & (np.abs(v) <= 75e3)
    a_max = {"on": 0.0, "lamda": 0.0, "lamda_he": 0.0}
    for t, (Ju, (nu, (g_H2, n_H2, g_He, n_He))) in enumerate(zip([1, 3], lines.items())):
        Gamma_He = c * g_He * (296/T)**n_He * p_He * c * 100 / (nu * 1e9) # HWHM [m/s]
        Gamma = {"on": c * g_H2 * (296/T)**n_H2 * p_H2 * c * 100 / (nu * 1e9) + Gamma_He,
                 "lamda": c * (R_out[Ju] + R_out[Ju-1]) / (4 * np.pi) / (nu * 1e9) + Gamma_He}
        a_max["lamda_he"] = max(a_max["lamda_he"],
                                (c * (R_out_he[Ju] + R_out_he[Ju-1]) / (4 * np.pi) / (nu * 1e9) / Delta).max())
        w = n * (2*Ju + 1) * np.exp(-E(Ju) / (k * T)) / Z * vol # optically thin LTE emission
        spec = {d: cube[d][t].sum(axis=(1,2)) - cube[d][t,0].sum() for d in cube} # minus star (channel 0)
        # normalisation: option off, Gaussian profiles sampled at the channels as in MCFOST
        # (the lines are narrower than the channels)
        ref_off = np.array([np.sum(w * np.exp(-(vi/Delta)**2) / (np.sqrt(np.pi) * Delta)) for vi in v])
        norm = spec["off"].sum() / ref_off.sum()
        assert np.all(spec["off"][wing] < 1e-6 * spec["off"].max()) # Gaussian: no wings
        for d in ["on", "lamda"]:
            a_max[d] = max(a_max[d], (Gamma[d] / Delta).max())
            ref = np.array([np.sum(w * Gamma[d] / (np.pi * (vi**2 + Gamma[d]**2)) * (1 + 1.5 * Delta**2 / vi**2))
                            for vi in v[[0] + list(np.where(wing)[0])]])
            ref = ref[1:] - ref[0] # same subtraction as for the cube (wing at 100 km/s)
            ratio = spec[d][wing] / (norm * ref)
            assert np.abs(ratio / ratio.mean() - 1).max() < 0.01, f"{d}, J={Ju}: wing shape"
            print(f"{d}, J={Ju}: wing level MCFOST / reference = {ratio.mean():.3f}")
            assert abs(ratio.mean() - 1) < 0.03, f"{d}, J={Ju}: wing level {ratio.mean():.3f}"
    for d in ["on", "lamda", "lamda_he"]:
        line = [l for l in stdout[d].splitlines() if "Pressure broadening: max a" in l][0]
        a = float(line.split("=")[1].split(",")[0])
        print(f"{d}: max a = {a} (MCFOST), {a_max[d]} (Python)")
        assert abs(a / a_max[d] - 1) < 1e-4, f"{d}: max a"


def read_lamda(path):
    # Levels (energy [cm^-1], weight) and collision partners (LAMDA id, temperatures,
    # [(upper, lower, rates), ...]) of a LAMDA file
    lines = [l.strip() for l in open(path, encoding="latin-1")]
    def after(key, start=0):
        return lines.index(key, start) + 1
    i = after("!NUMBER OF ENERGY LEVELS")
    n_levels = int(lines[i].split()[0])
    lev = [lines[i + 2 + j].split() for j in range(n_levels)]
    out = {"E": np.array([float(l[1]) for l in lev]), "g": np.array([float(l[2]) for l in lev]), "partners": []}
    i = after("!NUMBER OF COLL PARTNERS")
    for p in range(int(lines[i].split()[0])):
        i = after("!COLLISIONS BETWEEN", i)
        pid = int(lines[i].split()[0])
        n_trans = int(lines[after("!NUMBER OF COLL TRANS", i)].split()[0])
        i = after("!COLL TEMPS", i)
        temps = np.array([float(x) for x in lines[i].split()])
        i = after("!TRANS + UP + LOW + COLLRATES(cm^3 s^-1)", i)
        trans = []
        for j in range(n_trans):
            w = lines[i + j].split()
            trans.append((int(w[1]), int(w[2]), np.array([float(x) for x in w[3:]])))
        out["partners"].append((pid, temps, trans))
        i += n_trans
    return out


def test_seed_image():
    # With -seed, results are written in root_dir/seed=<n>: an image run with the same
    # seed must read the temperature computed there (J5: Tfile ignored seed_dir)
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref3.0_seed"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/seed.para"
    make_para("test_data/ref3.0/ref3.0.para", para, {})

    run_mcfost(para, root_dir, "-seed 7", timeout=300)
    assert os.path.isfile(root_dir+"/seed=7/data_th/Temperature.fits.gz")

    stdout = run_mcfost(para, root_dir, "-seed 7 -img 1.0", timeout=300)
    assert "seed=7/data_th/Temperature.fits.gz" in stdout
    assert os.path.isfile(output_file(root_dir+"/seed=7/data_1.0/RT.fits.gz"))


@pytest.mark.parametrize("args", ["0 1e-8", "150 1e-8", "2 1e-8", "x 1e-8", "1 abc"])
def test_mdot_option_invalid(args):
    # -Mdot <star> <Mdot>: the star number used to index a fixed-size array without
    # check (H6: -Mdot 0 or -Mdot 150 wrote outside the array); must stop with an error
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref3.0_mdot"
    clean_results(root_dir)
    result = subprocess.run((os.path.abspath(_mcfost_bin)+" test_data/ref3.0/ref3.0.para -op 1.0 -root_dir "
                             +root_dir+" -Mdot "+args).split(), capture_output=True, text=True, timeout=60)
    assert result.returncode != 0
    assert "-Mdot" in result.stdout


def test_mdot_option():
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref3.0_mdot"
    clean_results(root_dir)
    stdout = run_mcfost("test_data/ref3.0/ref3.0.para", root_dir, "-op 1.0 -Mdot 1 1e-8", timeout=60)
    assert "Mdot=" in stdout


def test_timing_option():
    # -timing: wall-clock time per phase, read by performance_suite/run_benchmark.sh
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref3.0_timing"
    clean_results(root_dir)
    stdout = run_mcfost("test_data/ref3.0/ref3.0.para", root_dir, "-no_SED -timing", timeout=300)
    timing = {l.split()[1]: float(l.split()[2]) for l in stdout.splitlines() if l.startswith(" TIMING")}
    # no dust_prop when the dust properties are read from a previous run (_dust_prop_th.tmp)
    assert {"total", "init", "opacity", "mc_temperature", "temperature"} <= timing.keys()
    assert timing["init"] <= timing["total"]


@pytest.mark.parametrize("case, opt, message", [
    ("nT", "-nT 50", "another temperature grid"),
    ("Tmax", "-Tmax_PAH 2500", "another temperature grid (-Tmax_PAH)"),
    ("grains", "", "does not match the grid or the grains"),
])
def test_temperature_file_mismatch(case, opt, message):
    # An image run reads the temperatures of a previous run: a Temperature_nRE file
    # computed with another temperature grid (-nT, -Tmax_PAH) or another number of
    # grain sizes must be refused (D1: it was read into arrays of another size)
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref4.1_PAH_Tfile_"+case
    clean_results(root_dir)
    os.makedirs(root_dir+"/data_th")
    for f in ["Temperature.fits.gz", "Temperature_nRE.fits.gz"]:
        shutil.copy("test_data/ref4.1_PAH/data_th/"+f, root_dir+"/data_th")
    para = root_dir+"/PAH.para"
    edits = {}
    if case == "grains": # 2 PAH sizes instead of 1
        edits = {"amin, amax": lambda line: "  3.5e-4  1e-3 3.5 2 amin, amax [mum], aexp, n_grains\n"
                 if line.split()[0] == "5e-4" else line}
    make_para("test_data/ref4.1_PAH/ref4.1_PAH.para", para, edits)
    result = subprocess.run((os.path.abspath(_mcfost_bin)+" "+para+" -root_dir "+root_dir+" -img 10 "+opt).split(),
                            capture_output=True, text=True, timeout=120)
    assert result.returncode != 0
    assert message in result.stdout, result.stdout[-2000:]


def test_mathis_field_option():
    # -Mathis_field requires -benchmark_SHG, given before or after it
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref4.1_PAH_Mathis_field"
    clean_results(root_dir)
    run_mcfost("test_data/ref4.1_PAH/ref4.1_PAH.para", root_dir,
               "-Mathis_field 1 -benchmark_SHG -disk_struct", timeout=120)
    result = subprocess.run((os.path.abspath(_mcfost_bin)+" test_data/ref4.1_PAH/ref4.1_PAH.para -root_dir "
                             +root_dir+" -Mathis_field 1 -disk_struct").split(), capture_output=True, text=True, timeout=120)
    assert result.returncode != 0
    assert "-Mathis_field can only be used with -benchmark_SHG" in result.stdout


def test_phantom_avg():
    # -phantom-avg: several phantom dumps read together and averaged (here the same dump
    # twice). The particles of all the files are kept with their mass divided by the
    # number of files, and the sinks are those of the first file. Reading several dumps
    # with sinks stopped with an allocation error
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "discF_00500_avg"
    clean_results(root_dir)
    dump = "test_data/discF_00500/discF_00500"
    stdout = run_mcfost("test_data/discF_00500/discF_00500.para", root_dir,
                        "-phantom-avg 2 "+dump+" "+dump+" -not_random_Voronoi -disk_struct", timeout=600)
    assert "There are now           2 stars in the model" in stdout
    # gas mass of the model: half of the gas mass of the particles of the 2 files
    m_particles = [float(l.split()[-2]) for l in stdout.splitlines() if "SPH gas mass is" in l][0]
    m_model = [float(l.split()[-2]) for l in stdout.splitlines() if "Total  gas mass in model" in l][-1]
    assert abs(m_model / (0.5 * m_particles) - 1.0) < 0.01


def write_gadget2_test_file(filename):
    # Synthetic Gadget-2 binary dump (format of read_gadget_binary_file): 2000 gas particles
    # with individual masses (0.01 Msun in total), 10 particles of type 1 with a mass in the
    # header (not stars), and 1 star of type 5 (1 Msun) with an individual mass
    import struct

    def record(f, data):
        b = data if isinstance(data, bytes) else data.tobytes()
        f.write(struct.pack("<i", len(b)) + b + struct.pack("<i", len(b)))

    ulength, udens = 3.29120e12, 2.00932e-04 # units of the reader
    au, Msun = 1.495978707e13, 1.988409870698051e33
    umass = udens * ulength**3
    rng = np.random.default_rng(1)
    ngas, ndm = 2000, 10
    npart = np.array([ngas, ndm, 0, 0, 0, 1], dtype="<i4")
    massarr = np.array([0.0, 1e-6, 0.0, 0.0, 0.0, 0.0], dtype="<f8") # 0: individual masses
    r = rng.uniform(10, 100, ngas) * au / ulength
    phi = rng.uniform(0, 2 * np.pi, ngas)
    pos = np.zeros((npart.sum(), 3), dtype="<f4")
    pos[:ngas] = np.c_[r * np.cos(phi), r * np.sin(phi), rng.normal(0, 0.05, ngas) * r]
    pos[ngas:ngas + ndm] = rng.uniform(-50, 50, (ndm, 3)) * au / ulength
    pos[-1] = [5 * au / ulength, 0, 0]
    masses = np.r_[np.full(ngas, 1e-2 * Msun / umass / ngas), [Msun / umass]].astype("<f4")
    zeros = np.zeros(ngas, "<f4")
    with open(filename, "wb") as f:
        record(f, b"HEAD" + struct.pack("<i", 264))
        header = npart.tobytes() + massarr.tobytes() + np.zeros(2, "<f8").tobytes() \
            + np.zeros(2, "<i4").tobytes() + npart.tobytes() + np.zeros(34, "<i4").tobytes()
        record(f, header[:256])
        for tag, arr in [(b"POS ", pos), (b"VEL ", np.zeros_like(pos)), (b"ID  ", np.arange(1, npart.sum() + 1, dtype="<i4")),
                         (b"MASS", masses), (b"U   ", zeros + 1e-3), (b"RHO ", zeros), (b"NE  ", zeros),
                         (b"NH  ", zeros), (b"HSML", (0.2 * r).astype("<f4"))]:
            record(f, tag + struct.pack("<i", arr.nbytes + 8))
            record(f, arr)


def test_gadget2_binary():
    # Gadget-2 reader: gas with individual masses (MASS block) was counted as stars, with a
    # zero gas mass; stars are the non-gas particles with individual masses
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "gadget2_test"
    clean_results(root_dir)
    os.makedirs(root_dir)
    write_gadget2_test_file(root_dir+"/gadget_test")
    stdout = run_mcfost("unit/mcfost2phantom.para", root_dir, "-gadget "+root_dir+"/gadget_test -disk_struct", timeout=300)
    assert "Found           1 stars in the Gadget-2 file" in stdout
    m_gas = [float(l.split()[-2]) for l in stdout.splitlines() if "Total  gas mass in model" in l][-1]
    assert abs(m_gas / 1e-2 - 1.0) < 0.01


# Pascucci et al. 2004 benchmark: SEDs and midplane temperatures compared with the
# RADMC and RADICAL results of the paper (distributed with the MCFOST utils).
# Optically thin cases run for every pull request, optically thick ones only locally (slow).
# Largest differences with MCFOST 4.1.16 (October 2026), SED (all wavelengths, >= 1 um
# for tau = 100 where some RADMC optical fluxes are 0) and midplane temperature: 3.9 % and
# 2.1 % (tau = 0.1), 8.1 % and 2.7 % (tau = 1), 15.6 % and 3.9 % (tau = 10), 15.6 % and
# 9.8 % (tau = 100); RADMC and RADICAL differ by up to 8, 23 and 7 % for tau = 1, 10, 100.
_pascucci_cases = [
    pytest.param("0.1", "01tau", 0.06, 0.0, 0.05),
    pytest.param("1", "1tau", 0.10, 0.0, 0.05),
    pytest.param("10", "10tau", 0.20, 0.0, 0.06, marks=pytest.mark.slow),
    pytest.param("100", "100tau", 0.20, 1.0, 0.12, marks=pytest.mark.slow),
]


def _pascucci_results_dir():
    utils = os.environ.get("MCFOST_UTILS", os.path.join("..", "utils"))
    return os.path.join(utils, "benchmarks", "Pascucci2004")


def _read_pascucci_seds(filename):
    # lambda [um], inclination [deg], lambda.L_lambda [erg/s]; 2 header lines (n_lambda, n_incl)
    rows = [l.split() for l in open(filename) if l.strip() and not l.lstrip().startswith(";")][2:]
    return np.array([[float(x) for x in r[:3]] for r in rows if len(r) >= 3])


@pytest.mark.parametrize("tau, ref_dir, sed_tol, lambda_min, temp_tol", _pascucci_cases)
def test_pascucci_benchmark(tau, ref_dir, sed_tol, lambda_min, temp_tol):
    if not compute_models:
        pytest.skip("Only run when computing models")
    results = _pascucci_results_dir()
    if not os.path.isdir(results):
        pytest.skip("Pascucci 2004 results not found in the MCFOST utils (mcfost -update_utils)")

    root_dir = "Pascucci2004_tau="+tau
    clean_results(root_dir)
    # the benchmark mode (isotropic scattering, tabulated cross-sections) is selected by the
    # name of the parameter file; +disk_struct writes the grid for the temperature comparison
    run_mcfost("benchmarks/Pascucci2004/Pascucci_tau="+tau+".para", root_dir, "-star_bb +disk_struct",
               timeout=3600)

    sed = fits.getdata(root_dir+"/data_th/sed_rt.fits.gz").astype(np.float64)
    temperature = fits.getdata(root_dir+"/data_th/Temperature.fits.gz").astype(np.float64)
    r_midplane = fits.getdata(root_dir+"/data_disk/grid.fits.gz")[0,0,0,:] # au

    au_to_cm = 1.495978707e13
    distance = 140 * 3.0856775814913673e18 # cm
    for code in ["RADMC", "RADICAL"]:
        ref = _read_pascucci_seds(results+"/"+code+"/"+ref_dir+"/allseds.dat")
        for k, incl in enumerate([12.5, 77.5]):
            ref_incl = ref[ref[:,1] == incl]
            # lambda.F_lambda [W/m2] at 140 pc -> lambda.L_lambda [erg/s]
            l_lambda = sed[0,0,k,:] * 1e3 * 4*np.pi * distance**2
            ratio = l_lambda / ref_incl[:,2]
            mask = ref_incl[:,0] >= lambda_min
            print(code, "i =", incl, "SED ratio:", ratio[mask].min(), ratio[mask].max())
            assert np.all(abs(ratio[mask] - 1) < sed_tol), \
                f"SED differs from {code} at i = {incl} deg by more than {sed_tol}"

        # midplane temperature: (r [cm], theta [rad], T [K]), theta closest to pi/2
        dtemp = np.loadtxt(results+"/"+code+"/"+ref_dir+"/dtemp.dat", skiprows=1)
        theta = np.unique(dtemp[:,1])
        theta_mid = theta[np.argmin(abs(theta - np.pi/2))]
        mid = dtemp[dtemp[:,1] == theta_mid]
        r = mid[:,0] / au_to_cm
        T_mcfost = np.interp(np.log(r), np.log(r_midplane), temperature[0,:])
        ratio = T_mcfost / mid[:,2]
        print(code, "midplane temperature ratio:", ratio.min(), ratio.max())
        assert np.all(abs(ratio - 1) < temp_tol), \
            f"midplane temperature differs from {code} by more than {temp_tol}"


# Camps et al. 2015 benchmark of the stochastic heating of dust grains (silicate, graphite
# and PAH mixture exposed to 17 imposed radiation fields, mcfost -benchmark_SHG): emissivities
# compared with DustEM from 3 to 1000 um (the codes of the paper agree within about 10 %),
# and energy balance of each grain size. Driver in benchmarks/Camps2015, data in the utils.
# Largest differences (31/10/2026): emissivity / DustEM 0.88-1.05 (median 0.98-1.02; the
# other codes of the paper / DustEM: 0.48-1.42), emitted / absorbed power 0.97-1.00 per
# grain size. Local runs only.
@pytest.mark.slow
def test_camps2015_SHG_benchmark():
    if not compute_models:
        pytest.skip("Only run when computing models")
    import sys
    sys.path.insert(0, "benchmarks/Camps2015")
    import shg_benchmark as shg
    try:
        shg.download()
    except OSError as e:
        pytest.skip(f"benchmark data not available ({e})")

    workdir = os.path.abspath("Camps2015_SHG")
    shutil.rmtree(workdir, ignore_errors=True)
    failed = shg.run(os.path.abspath(_mcfost_bin), workdir, list(shg.GRAINS), shg.FIELDS)
    assert not failed, f"mcfost failed for {failed}"

    for (field, grain), ratios in shg.compare(workdir, list(shg.GRAINS), shg.FIELDS).items():
        balance, dustem = ratios["E_em/E_abs"], ratios["DustEM"]
        assert np.all(abs(balance - 1) < 0.06), f"{field} {grain}: energy not conserved"
        assert abs(np.median(dustem) - 1) < 0.03, f"{field} {grain}: emissivity differs from DustEM"
        assert np.all(abs(dustem - 1) < 0.15), f"{field} {grain}: emissivity differs from DustEM"


# Pinte et al. 2009 benchmark (very optically thick disc, anisotropic scattering), following
# the comparisons of the paper (Sect. 4): SEDs and images relative to the average of the
# codes, temperatures, 11 pixel wide cuts in the images and polarisation maps. Results of
# the codes distributed with the MCFOST utils. Long tests (local runs only).
# Largest differences with MCFOST 4.1.16 over several runs (October 2026):
# - SED per wavelength relative to the average of MCMax and MCFOST 2009 (which agree within
#   2-7 %): 21 % up to 76 deg, from the Monte Carlo noise of the ray-traced scattered thermal
#   emission at 2-4 um (the paper finds 20 %); closer to edge-on MCMax and MCFOST 2009 differ
#   by up to 65 % near 1 um, only the median over wavelength is compared there;
# - temperatures inside the disc: 7.6 % (tau = 1e3), 19 % (tau = 1e6, inner au, where
#   MCMax and TORUS differ by a similar amount).
# - tau = 1e6 images at 69.5 and 87.1 deg (paper Figs. 7 and 8), rt2 with -rt2_angles 45 and
#   rt1 with 1.28e7 packets, cuts through the two disc surfaces and through the centre:
#   flux 17 % per point with rt2 and up to 31 % with rt1 (Monte Carlo noise, lower surface at
#   69.5 deg, where MCFOST 2009 and MCMax differ by 23 %), medians 9 % with rt2 and up to
#   14 % with rt1 (same cut), polarisation degree 0.12 (rt1). Slightly
#   looser than in the paper (10 %, 0.05) because the 2009 maps predate the 2026 fix of the
#   polarisation in multiple scattering, which changes the dark lane and the polarisation.
_pinte2009_cases = [
    pytest.param("1e3", 0.15, "", marks=pytest.mark.slow),
    pytest.param("1e6", 0.25, "-diff_approx", marks=pytest.mark.slow),
]
_pinte2009_inclinations = ["18.2", "31.8", "41.4", "49.5", "56.6", "63.3", "69.5", "75.5", "81.4", "87.1"]


def _pinte2009_results():
    utils = os.environ.get("MCFOST_UTILS", os.path.join("..", "utils"))
    results = os.path.join(utils, "benchmarks", "Pinte2009")
    if not os.path.isdir(results):
        pytest.skip("Pinte 2009 results not found in the MCFOST utils (mcfost -update_utils)")
    return results


def _log_interp(x, xp, fp):
    return np.exp(np.interp(np.log(x), np.log(xp), np.log(np.maximum(fp, 1e-300))))


@pytest.mark.parametrize("tau, temp_tol, opt", _pinte2009_cases)
def test_pinte2009_benchmark(tau, temp_tol, opt):
    if not compute_models:
        pytest.skip("Only run when computing models")
    results = _pinte2009_results()

    root_dir = "Pinte2009_tau="+tau
    clean_results(root_dir)
    # -diff_approx (tau = 1e6): temperature of the optically thick midplane, not reached by
    # the packets, from the diffusion approximation (1 K otherwise)
    run_mcfost("benchmarks/Pinte2009/Pinte2009_tau="+tau+".para", root_dir,
               "-star_bb +disk_struct "+opt, timeout=3600)

    # SEDs (lambda.F_lambda [W/m2] at 140 pc) relative to the average of MCMax and MCFOST 2009
    sed_file = fits.open(root_dir+"/data_th/sed_rt.fits.gz")
    sed = sed_file[0].data.astype(np.float64)
    wl = sed_file[1].data.astype(np.float64)         # micron
    for k, incl in enumerate(_pinte2009_inclinations):
        n = round(np.degrees(np.arccos(0.95 - 0.1*k)))
        refs = [np.loadtxt(results+"/"+f, comments="#") for f in
                ["mcmax/tau="+tau+"_aniso/SED/SED"+incl+".dat",
                 "mcfost/tau="+tau+"_aniso/SED/tau="+tau+"_aniso_inc{:03d}.dat".format(n)]]
        average = np.mean([_log_interp(wl, ref[:,0], ref[:,1]) for ref in refs], axis=0)
        mask = average > 1e-3 * average.max()
        ratio = sed[0,0,k,mask] / average[mask]
        print("i =", incl, "SED / average:", ratio.min(), ratio.max(), "median", np.median(ratio))
        assert abs(np.median(ratio) - 1) < 0.12, f"SED differs from the reference codes at i = {incl} deg"
        if float(incl) < 80:
            assert np.all(abs(ratio - 1) < 0.25), f"SED differs from the reference codes at i = {incl} deg"

    T = fits.getdata(root_dir+"/data_th/Temperature.fits.gz").astype(np.float64) # (z, r)
    grid = fits.getdata(root_dir+"/data_disk/grid.fits.gz")
    r = grid[0,0,0,:]

    # midplane: radius [au], T [K]
    for code, filename in [("MCMax", "mcmax/tau="+tau+"_aniso/T/midplane_temp_tau"+tau+".dat"),
                           ("TORUS", "torus/tau="+tau+"_aniso/T/tau="+tau+"_aniso_radial.dat"),
                           ("MCFOST 2009", "mcfost/tau="+tau+"_aniso/T/Radial_temp_tau="+tau+".txt")]:
        ref = np.loadtxt(results+"/"+filename, comments="#")
        ref = ref[(ref[:,0] >= r.min()) & (ref[:,0] <= r.max())] # some codes extend beyond the disc
        if code == "MCFOST 2009" and opt == "-diff_approx":
            # MCFOST 2009 used the 1+1D (vertical) diffusion approximation, which has no radial
            # transport and is too cold just behind the inner rim (25-34 % below the 2D solution at
            # 0.108-0.119 au, which agrees with MCMax and TORUS there)
            ref = ref[ref[:,0] >= 0.13]
        ratio = np.interp(np.log(ref[:,0]), np.log(r), T[0,:]) / ref[:,1]
        print(code, "midplane temperature ratio:", ratio.min(), ratio.max())
        assert np.all(abs(ratio - 1) < temp_tol), f"midplane temperature differs from {code}"

    # vertical cuts: z [au], T [K], at R = 0.2 and 200 au (z of the cells interpolated in log r)
    for R, label in [(0.2, "0.2AU"), (200., "200AU")]:
        i = np.searchsorted(r, R)
        f = np.log(R/r[i-1]) / np.log(r[i]/r[i-1])
        z = np.exp((1-f) * np.log(grid[1,0,:,i-1]) + f * np.log(grid[1,0,:,i]))
        T_R = (1-f) * T[:,i-1] + f * T[:,i]
        for code, filename in [("MCMax", "mcmax/tau="+tau+"_aniso/T/vertical_temp_"+label+"_tau"+tau+".dat"),
                               ("MCFOST 2009", "mcfost/tau="+tau+"_aniso/T/Vertical_temp_R="+label+"_tau="+tau+".txt")]:
            ref = np.loadtxt(results+"/"+filename, comments="#")
            z_ref = abs(ref[:,0])
            mask = (z_ref >= z.min()) & (z_ref <= z.max())
            ratio = np.interp(np.log(z_ref[mask]), np.log(z), T_R) / ref[mask,1]
            print(code, "temperature ratio at R =", R, "au:", ratio.min(), ratio.max())
            assert np.all(abs(ratio - 1) < temp_tol), f"temperature at R = {R} au differs from {code}"

    if tau == "1e6":
        # both ray-tracing methods: rt2 with a finer angular sampling of the scattered radiation
        # field (the default 15 directions smooth the forward scattering peak of the 1 um grains,
        # making the near side of the disc next to the star 30-40 % too faint), and rt1
        _check_pinte2009_images(root_dir, results, "-rt2 -rt2_angles 45", 0.12, 0.30)
        # rt1 is noisier, in particular on the faint lower surface at 69.5 deg (median 0.87-0.98
        # of the reference average from run to run): looser medians and points
        _check_pinte2009_images(root_dir, results, "-rt1 -nphot_img 1.28e7", 0.20, 0.40)


def _check_pinte2009_images(root_dir, results, opt, median_tol, flux_tol):
    # 1 um images and linear polarisation maps of the tau = 1e6 model at 69.5 and 87.1 deg
    # (paper Figs. 7 and 8): 11 pixel wide cuts through the upper and lower disc surfaces
    # (brightest rows of the reference images at least 15 pixels from the star) and through
    # the centre. Flux relative to the average of MCFOST 2009 and MCMax, polarisation degree
    # relative to the average of MCFOST 2009, MCMax and Pinball. Stellar pixels excluded.
    shutil.rmtree(root_dir+"/data_1.0", ignore_errors=True)
    run_mcfost("benchmarks/Pinte2009/Pinte2009_tau=1e6.para", root_dir, "-star_bb -img 1.0 "+opt, timeout=3600)
    image = fits.getdata(output_file(root_dir+"/data_1.0/RT.fits.gz")).astype(np.float64) # (Stokes, az, incl, y, x)
    c = image.shape[-1] // 2
    star = (slice(c-3, c+4), slice(c-3, c+4))

    for k, incl, n in [(6, "69.5", 70), (9, "87.1", 87)]:
        I = image[0,0,k].copy()
        P = np.sqrt(image[1,0,k]**2 + image[2,0,k]**2) / np.maximum(I, 1e-300)
        I_ref = [fits.getdata(results+"/mcfost/tau=1e6_aniso/images/intensity_map_inc{:03d}.fits.gz".format(n)),
                 fits.getdata(results+"/mcmax/tau=1e6_aniso/images/ImageF_i"+incl+"_l00001.00_fov00900.0.fits")]
        P_ref = [fits.getdata(results+"/mcfost/tau=1e6_aniso/pola/linear_polarization_map_inc{:03d}.fits.gz".format(n)),
                 fits.getdata(results+"/mcmax/tau=1e6_aniso/pola/ImageP_i"+incl+"_l00001.00_fov00900.0.fits"),
                 fits.getdata(results+"/pinball/pola/pola_inc{:d}.fits".format(n))]
        I_ref = [np.array(a, dtype=np.float64) for a in I_ref]
        for a in [I] + I_ref:
            a[star] = np.nan
        I_avg = np.mean(I_ref, axis=0)
        P_avg = np.mean([np.array(a, dtype=np.float64) for a in P_ref], axis=0)

        column = np.nanmean(I_avg[:,c-5:c+6], axis=1)
        upper = c + 15 + int(np.nanargmax(column[c+15:c+100]))
        lower = c - 100 + int(np.nanargmax(column[c-100:c-15]))
        for name, rows, cols, axis in [("upper surface", slice(upper-5, upper+6), slice(None), 0),
                                       ("lower surface", slice(lower-5, lower+6), slice(None), 0),
                                       ("vertical", slice(None), slice(c-5, c+6), 1)]:
            flux = np.nanmean(I[rows,cols], axis=axis)
            flux_ref = np.nanmean(I_avg[rows,cols], axis=axis)
            mask = np.isfinite(flux_ref) & (flux_ref > 0.1 * np.nanmax(flux_ref)) # where the flux is significant
            ratio = flux[mask] / flux_ref[mask]
            dP = np.nanmean(P[rows,cols], axis=axis)[mask] - np.nanmean(P_avg[rows,cols], axis=axis)[mask]
            print(opt, "i =", incl, name, "cut: flux / average", ratio.min(), ratio.max(), "median", np.median(ratio),
                  "polarisation - average", dP.min(), dP.max())
            assert abs(np.median(ratio) - 1) < median_tol, f"1 um image differs from the reference codes ({opt}, {name} cut, i = {incl} deg)"
            assert np.all(abs(ratio - 1) < flux_tol), f"1 um image differs from the reference codes ({opt}, {name} cut, i = {incl} deg)"
            assert np.all(abs(dP) < 0.15), f"polarisation degree differs from the reference codes ({opt}, {name} cut, i = {incl} deg)"


# Pinte et al. 2009 benchmark, temperatures with isotropic scattering (compared with RADMC,
# ProDiMo, TORUS and MCFOST 2009) and without scattering (RADICAL, ProDiMo, MCFOST 2009),
# tau = 1e3. Largest differences with MCFOST 4.1.16 (October 2026): medians 3 %, points
# 14 % (isotropic, ProDiMo at 200 au) and 18 % (no scattering, ProDiMo and RADICAL near
# the inner and outer edges, where their grids are coarser).
def _read_radmc_struct(filename):
    # RADMC / RADICAL structure file: spherical grid (r [cm], theta from the pole [rad]) and
    # temperature array (ir, itheta); returns the midplane temperature profile (r [au], T [K])
    blocks = {}
    key = None
    for line in open(filename):
        if line.startswith("#"):
            key = line.strip("# \n")
            blocks[key] = []
        else:
            blocks[key].extend(float(x) for x in line.split())
    nr, nt = (int(x) for x in blocks["NR,NT"])
    r = np.array(blocks["Spherical radius grid [cm] (middle of cell)"]) / 1.495978707e13
    theta = np.array(blocks["Theta grid [rad, from pole] (middle of cell)"])
    T = np.array(blocks["Temperature array (for ir=0,nr-1 do for it=0,nt-1 do ...)"]).reshape(nr, nt)
    return r, T[:, np.argmin(abs(theta - np.pi/2))]


@pytest.mark.slow
@pytest.mark.parametrize("case, opt", [("iso", "-isotropic"), ("no_scatt", "-no_scattering")])
def test_pinte2009_temperature(case, opt):
    if not compute_models:
        pytest.skip("Only run when computing models")
    utils = os.environ.get("MCFOST_UTILS", os.path.join("..", "utils"))
    results = os.path.join(utils, "benchmarks", "Pinte2009")
    if not os.path.isdir(results):
        pytest.skip("Pinte 2009 results not found in the MCFOST utils (mcfost -update_utils)")

    root_dir = "Pinte2009_tau=1e3_"+case
    clean_results(root_dir)
    run_mcfost("benchmarks/Pinte2009/Pinte2009_tau=1e3.para", root_dir, "-star_bb +disk_struct "+opt, timeout=3600)
    T = fits.getdata(root_dir+"/data_th/Temperature.fits.gz").astype(np.float64) # (z, r)
    grid = fits.getdata(root_dir+"/data_disk/grid.fits.gz")
    r = grid[0,0,0,:]

    def load(filename, skip=0):
        return np.loadtxt(results+"/"+filename, comments="#", skiprows=skip)

    prodimo = "prodimo/tau=1e3_"+case+"/T/ProDiMo_ltau3_"
    mcfost09 = "mcfost/tau=1e3_"+case+"/T/"
    midplane = {"ProDiMo": load(prodimo+"z0.0.dat")[:,[0,2]], "MCFOST 2009": load(mcfost09+"Radial_temp_tau=1e3.txt")}
    if case == "iso":
        midplane["RADMC"] = np.transpose(_read_radmc_struct(results+"/radmc/tau=1e3_iso/T/struct_3E-8.out"))
        midplane["TORUS"] = load("torus/tau=1e3_iso/T/tau=1e3_iso_radial.dat")
    else:
        midplane["RADICAL"] = np.transpose(_read_radmc_struct(results+"/radical/tau=1e3_no_scatt/T/struct_3E-8_noscat_radical.out"))
    # vertical cuts (z [au], T [K]); ProDiMo files have 2 header lines without "#"
    vertical = {(0.2, "ProDiMo"): load(prodimo+"r0.2.dat", 2)[:,[1,2]],
                (200., "ProDiMo"): load(prodimo+"r200.dat", 2)[:,[1,2]],
                (0.2, "MCFOST 2009"): load(mcfost09+"Vertical_temp_R=0.2AU_tau=1e3.txt"),
                (200., "MCFOST 2009"): load(mcfost09+"Vertical_temp_R=200AU_tau=1e3.txt")}

    for code, ref in midplane.items():
        ref = ref[(ref[:,0] >= r.min()) & (ref[:,0] <= r.max())]
        ratio = np.interp(np.log(ref[:,0]), np.log(r), T[0,:]) / ref[:,1]
        print(code, "midplane temperature ratio:", ratio.min(), ratio.max(), "median", np.median(ratio))
        assert abs(np.median(ratio) - 1) < 0.05, f"midplane temperature differs from {code}"
        assert np.all(abs(ratio - 1) < 0.25), f"midplane temperature differs from {code}"

    for (R, code), ref in vertical.items():
        i = np.searchsorted(r, R)
        f = np.log(R/r[i-1]) / np.log(r[i]/r[i-1])
        z = np.exp((1-f) * np.log(grid[1,0,:,i-1]) + f * np.log(grid[1,0,:,i]))
        T_R = (1-f) * T[:,i-1] + f * T[:,i]
        z_ref = abs(ref[:,0])
        mask = (z_ref >= z.min()) & (z_ref <= z.max())
        ratio = np.interp(np.log(z_ref[mask]), np.log(z), T_R) / ref[mask,1]
        print(code, "temperature ratio at R =", R, "au:", ratio.min(), ratio.max(), "median", np.median(ratio))
        assert abs(np.median(ratio) - 1) < 0.05, f"temperature at R = {R} au differs from {code}"
        assert np.all(abs(ratio - 1) < 0.25), f"temperature at R = {R} au differs from {code}"


def test_image_inner_rim():
    # Images of a disc whose inner rim (0.1 au) is much smaller than a pixel (3.6 au): the
    # pixels near the star must be sub-divided finely enough to resolve the rim. Pinte et al.
    # (2009) disc, tau = 1e3, 1 um, thermal emission (ray traced, no Monte Carlo noise for a
    # given temperature) integrated over the image, compared with an image zoomed 450 times
    # (2 au field, rim resolved, within 0.3 % of the same image without adaptive sub-pixels).
    # Without the geometric refinement near the rim, the rim was missed or over-weighted:
    # 6e-5 to 0.3 of the zoomed flux at 3 inclinations (January 2027); now within 1 %.
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "Pinte2009_inner_rim"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/rim.para"
    make_para("benchmarks/Pinte2009/Pinte2009_tau=1e3.para", para,
              {"nbr_photons_eq_th": set_first_value("1.28e5"),
               "compute temperature?": set_first_values("T F F"),
               "RT: imin, imax, n_incl": set_first_values("0. 90. 3")})
    run_mcfost(para, root_dir, "-star_bb")
    run_mcfost(para, root_dir, "-star_bb -img 1.0")
    os.rename(root_dir+"/data_1.0", root_dir+"/data_1.0_coarse")
    run_mcfost(para, root_dir, "-star_bb -img 1.0 -zoom 450")

    # (Stokes + contributions, az, incl, y, x), thermal emission is the 7th image
    coarse = fits.getdata(output_file(root_dir+"/data_1.0_coarse/RT.fits.gz")).astype(np.float64)
    zoom = fits.getdata(output_file(root_dir+"/data_1.0/RT.fits.gz")).astype(np.float64)
    ratio = coarse[6,0].sum(axis=(-2,-1)) / zoom[6,0].sum(axis=(-2,-1))
    print("1 um thermal flux, coarse / zoomed image:", ratio)
    assert np.all(abs(ratio - 1) < 0.03), "inner rim not resolved in the 1 um image"


def test_sublimation_image():
    # An image run after a temperature run with dust sublimation must read back
    # the sublimation radius and use the same inner radius as the temperature run
    if not compute_models:
        pytest.skip("Only run when computing models")
    # ref4.1_hydrostatic with hydrostatic equilibrium turned off: a single-zone 4.1 disk
    root_dir = "ref4.1_sublimation"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/sublimation.para"
    with open("test_data/ref4.1_hydrostatic/ref4.1_hydrostatic.para") as f_in, open(para, "w") as f_out:
        for line in f_in:
            if "sublimate dust" in line:
                line = line.replace("F", "T", 1)
            elif "hydostatic equilibrium" in line:
                line = line.replace("T", "F", 1)
            f_out.write(line)

    # -no_diff_approx: with the default grid, the first cells are optically thick once rmin moves inwards
    def run(opt):
        result = subprocess.run((_mcfost_bin+" "+para+" -no_diff_approx -root_dir "+root_dir+" "+opt).split(),
                                capture_output=True, text=True)
        print(result.stdout)
        assert result.returncode == 0, result.stdout[-2000:]
        return [l for l in result.stdout.splitlines() if "New minimum radius" in l]

    rmin_th = run("")
    rmin_img = run("-img 1.0")
    assert len(rmin_th) == 1 and len(rmin_img) == 1
    rmin_th = float(rmin_th[0].split()[-2])
    rmin_img = float(rmin_img[0].split()[-2])
    assert rmin_th > 0.0
    assert abs(rmin_img - rmin_th) < 1e-6 * rmin_th
    assert os.path.isfile(output_file(root_dir+"/data_1.0/RT.fits.gz"))

    # The radial grid must follow the inner radius moved by sublimation: otherwise the
    # first radial cell spans from the sublimation radius to the original inner radius
    # and reaches unphysical temperatures (~2e4 K). Silicates sublimate at 1500 K here.
    T = fits.getdata(root_dir+"/data_th/Temperature.fits.gz")
    assert T.max() < 2000.0


def make_para(src, dst, edits):
    # Writes a copy of the parameter file src to dst. edits maps a text found on a
    # line (e.g. the comment of a parameter) to a function returning the new line.
    with open(src) as f_in, open(dst, "w") as f_out:
        for line in f_in:
            for key, edit in edits.items():
                if key in line:
                    line = edit(line)
            f_out.write(line)


def set_first_value(value):
    # replaces the first value of a parameter line, keeping the rest of the line
    return lambda line: "  "+value+" "+" ".join(line.split()[1:])+"\n"


def set_first_values(values):
    # replaces the first values of a parameter line (as many as given, separated by
    # spaces), keeping the rest of the line
    n = len(values.split())
    return lambda line: "  "+values+" "+" ".join(line.split()[n:])+"\n"


def run_mcfost(para, root_dir, opt="", cwd=None, threads=None, timeout=None):
    # cwd: directory to run from (para and root_dir are then relative to it), e.g. to
    # pick up dust files placed in the run directory, which is searched first
    # threads: number of OpenMP threads (default: environment)
    # timeout: maximum run time [s], the test fails if it is exceeded
    env = None
    if threads is not None:
        env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    result = subprocess.run((os.path.abspath(_mcfost_bin)+" "+para+" -root_dir "+root_dir+" "+opt).split(),
                            capture_output=True, text=True, cwd=cwd, env=env, timeout=timeout)
    print(result.stdout)
    assert result.returncode == 0, result.stdout[-3000:]
    return result.stdout


def read_sublimation(root_dir):
    # Temperature (one value per cell) and sublimation mask (n_cells, n_grains or n_zones),
    # both in the internal cell order
    T = fits.getdata(root_dir+"/data_th/Temperature.fits.gz").ravel()
    mask = fits.getdata(root_dir+"/data_th/sublimation_mask.fits.gz") > 0.5
    assert mask.shape[0] == T.size
    return T, mask


def utils_T_sub(dust_file):
    # constant sublimation temperature of a dust file of the MCFOST utils (2nd value of
    # the first non-comment line), used with -constant_sublimation_temperature
    with open(os.path.join(os.environ["MCFOST_UTILS"], "Dust", dust_file)) as f:
        for line in f:
            if not line.lstrip().startswith("#"):
                return float(line.split()[1])


def flux_conservation(stdout):
    lines = [l for l in stdout.splitlines() if "Flux conservation" in l]
    assert len(lines) == 1
    return abs(float(lines[0].split()[4]))


def test_sublimation_front():
    # Single-zone 4.1 disk with its inner radius inside the sublimation radius: the
    # sublimation front is found by iterating the temperature calculation. At
    # convergence, the remaining dust is below T_sub and the sublimated cells (where a
    # trace of dust gives the test-particle temperature) are above it, within the
    # Monte Carlo hysteresis band. The constant sublimation temperature of the dust
    # file is used (the density-dependent law is tested in test_sublimation_power_law).
    if not compute_models:
        pytest.skip("Only run when computing models")
    T_sub = utils_T_sub("Draine_Si_sUV.dat")
    root_dir = "ref4.1_sublimation_front"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/front.para"
    make_para("test_data/ref4.1_hydrostatic/ref4.1_hydrostatic.para", para,
              {"sublimate dust": set_first_value("T"),
               "hydostatic equilibrium": set_first_value("F"),
               "Rin, edge, Rout": set_first_value("0.03")})

    stdout = run_mcfost(para, root_dir, "-no_diff_approx -constant_sublimation_temperature")
    assert "Dust sublimation converged" in stdout
    assert flux_conservation(stdout) < 2.0

    T, mask = read_sublimation(root_dir)
    sublimated = mask.any(axis=1)
    assert sublimated.sum() > 100
    assert T[~sublimated].max() < 1.1 * T_sub
    assert T[sublimated].min() > 0.9 * T_sub


def test_sublimation_multi_population():
    # Two zones and three populations (ref4.1_multi in LTE): silicates sublimate in
    # the inner zone, the ice-coated grains of the outer zone beyond the snow line, and
    # PAHs never sublimate. Each population sublimates independently (variable dust).
    # Only the innermost zone is extended to the sublimation radius (no overlapping
    # grid regions). The outer zone starts at 10 au, where the ice would not reach the
    # sublimation temperature of the utils (165 K): a copy of ice_opct.dat with
    # T_sub = 100 K is placed in the run directory, which is searched first.
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref4.1_multi_sublimation"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/multi.para"
    make_para("test_data/ref4.1_multi/ref4.1_multi.para", para,
              {"sublimate dust": set_first_value("T"),
               "Heating method": set_first_value("1"),
               "nbr_photons_eq_th": set_first_value("1.28e5"),
               # inner zone only (the outer zone starts at 10 au)
               "Rin, edge, Rout": lambda line: set_first_value("0.03")(line) if line.split()[0] == "1." else line})
    T_sub_ice = 100.0
    with open(os.path.join(os.environ["MCFOST_UTILS"], "Dust", "ice_opct.dat")) as f_in, \
         open(root_dir+"/ice_opct.dat", "w") as f_out:
        data_line = False
        for line in f_in:
            if not data_line and not line.lstrip().startswith("#"):
                line = line.split()[0]+" "+str(T_sub_ice)+"\n"
                data_line = True
            f_out.write(line)

    stdout = run_mcfost("multi.para", ".", "-no_diff_approx -no_SED -constant_sublimation_temperature",
                        cwd=root_dir)
    assert "Dust sublimation converged" in stdout

    T, mask = read_sublimation(root_dir)
    # grain sizes : 50 silicates (inner zone), 50 silicate + ice (outer zone), 1 PAH
    assert mask.shape[1] == 101
    silicates, ices, pah = mask[:,0:50], mask[:,50:100], mask[:,100]
    assert silicates.any()
    assert ices.any()
    assert not pah.any()
    assert T[silicates.any(axis=1)].min() > 0.7 * utils_T_sub("Draine_Si_sUV.dat")
    assert T[ices.any(axis=1)].min() > 0.7 * T_sub_ice


def test_sublimation_hydrostatic():
    # Hydrostatic equilibrium and sublimation iterated together: the gas structure,
    # dust redistribution and sublimation mask are updated in the same physics loop
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref4.1_sublimation_hydrostatic"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/hydro.para"
    make_para("test_data/ref4.1_hydrostatic/ref4.1_hydrostatic.para", para,
              {"sublimate dust": set_first_value("T"),
               "Rin, edge, Rout": set_first_value("0.03"),
               "nbr_photons_eq_th": set_first_value("1.28e5")})

    stdout = run_mcfost(para, root_dir, "-no_diff_approx -n_iter_physics 4")
    assert "Updating hydrostatic equilibrium" in stdout
    assert "Updating dust sublimation" in stdout
    assert os.path.isfile(root_dir+"/data_disk/gas_density.fits.gz")

    T, mask = read_sublimation(root_dir)
    assert np.isfinite(T).all()
    assert mask.any()

    # Image: the structure of the temperature run is restored in the same order (grid
    # extended to the sublimation radius, then hydrostatic density, then sublimation
    # mask), otherwise the grid redefinition overwrites the hydrostatic density
    stdout = run_mcfost(para, root_dir, "-img 1.0")
    lines = stdout.splitlines()
    def first_line(text):
        return next(i for i, l in enumerate(lines) if text in l)
    assert first_line("Reading sublimation file") < first_line("Restoring hydrostatic density") \
        < first_line("Reading sublimation mask")
    assert os.path.isfile(output_file(root_dir+"/data_1.0/RT.fits.gz"))


def test_hydrostatic_dark_zone():
    # Hydrostatic equilibrium with a dark zone (ref4.1_hydrostatic, 1e-2 Msun of dust smaller than
    # 1 micron): the diffusion approximation is applied after each Monte Carlo step, the dark zone
    # is redefined after each density update, and the mid-plane is not left at 1 K
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref4.1_hydrostatic_dark_zone"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/hydro.para"
    make_para("test_data/ref4.1_hydrostatic/ref4.1_hydrostatic.para", para,
              {"dust mass": set_first_value("1.e-2"),
               "amin, amax": set_first_values("0.03 1.0"),
               "nbr_photons_eq_th": set_first_value("1.28e5")})

    n_iter = 3
    stdout = run_mcfost(para, root_dir, "-n_iter_physics "+str(n_iter))
    assert stdout.count("Temperature computed with 2D diffusion approximation") == n_iter
    n_dark = [int(l.split("updated:")[1].split()[0]) for l in stdout.splitlines() if "Dark zone updated" in l]
    assert len(n_dark) == n_iter - 1
    assert min(n_dark) > 0

    hdu = fits.open(root_dir+"/data_th/Temperature.fits.gz")
    assert hdu[0].header["DIFF_APPROX"]
    T = hdu[0].data
    assert np.isfinite(T).all()
    assert T[0, 20:90].min() > 1.5 # mid-plane in the dark zone (radial cells 18 to 94)


def test_sublimation_sed_only():
    # SED computed without the temperature calculation (-no_T), from the temperature,
    # sublimation radius and sublimation mask of a previous run: same SED as the one
    # computed after the temperature calculation (without the mask, the sublimated
    # cells keep their dust at the test-particle temperature: ~2.5 x the 1-5 micron flux)
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref4.1_sublimation_sed"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/sed.para"
    make_para("test_data/ref4.1_hydrostatic/ref4.1_hydrostatic.para", para,
              {"sublimate dust": set_first_value("T"),
               "hydostatic equilibrium": set_first_value("F"),
               "Rin, edge, Rout": set_first_value("0.03")})
    opt = "-no_diff_approx -constant_sublimation_temperature"

    run_mcfost(para, root_dir, opt)
    sed_full = fits.getdata(root_dir+"/data_th/sed_rt.fits.gz")
    # the SED files are not overwritten
    for f in glob.glob(root_dir+"/data_th/sed_*.fits.gz"):
        os.remove(f)

    stdout = run_mcfost(para, root_dir, opt+" -no_T")
    assert "Reading sublimation mask" in stdout
    sed = fits.getdata(root_dir+"/data_th/sed_rt.fits.gz")
    # total flux (first contribution), all inclinations and wavelengths
    ratio = sed[0] / np.where(sed_full[0] > 0, sed_full[0], 1.0)
    assert abs(np.median(ratio) - 1.0) < 0.02
    assert ratio.max() < 1.3


def test_sublimation_per_grain_size():
    # nLTE grains have one temperature per grain size: the small (hotter) ice-coated
    # grains of ref4.1_multi sublimate over a larger region than the large ones, and
    # some cells are only partially sublimated. PAHs (nRE) never sublimate.
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref4.1_multi_sublimation_nlte"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/multi_nlte.para"
    make_para("test_data/ref4.1_multi/ref4.1_multi.para", para,
              {"sublimate dust": set_first_value("T"),
               "nbr_photons_eq_th": set_first_value("1.28e5"),
               "Rin, edge, Rout": lambda line: set_first_value("0.03")(line) if line.split()[0] == "1." else line})

    stdout = run_mcfost(para, root_dir, "-no_diff_approx -no_SED")
    assert "Dust sublimation converged" in stdout

    T, mask = read_sublimation(root_dir)
    # grain sizes : 50 silicates (LTE), 50 silicate + ice (nLTE, T_sub = 100 K), 1 PAH (nRE)
    ices, pah = mask[:,50:100], mask[:,100]
    n_cells_per_size = ices.sum(axis=0)
    assert n_cells_per_size[0] > 0
    assert n_cells_per_size[0] > n_cells_per_size[-1]
    assert (ices.any(axis=1) & ~ices.all(axis=1)).sum() > 0
    assert not pah.any()


def test_sublimation_power_law():
    # Density-dependent sublimation temperature, read from a .sub file next to the
    # optical indices file: T_sub = T0 (rho_gas / rho0)^gamma (Pollack et al. 1994).
    # The .sub file is placed in the run directory (searched before the utils dust
    # directory) so that it does not affect the other tests. At convergence, each cell
    # is on the correct side of its own T_sub(rho), within the hysteresis band, and the
    # sublimation temperature varies along the curved front (dense midplane hotter).
    # -constant_sublimation_temperature ignores the .sub file.
    if not compute_models:
        pytest.skip("Only run when computing models")
    T0, rho0, gamma = 2000.0, 1.0, 0.0195
    root_dir = "ref4.1_sublimation_power_law"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    make_para("test_data/ref4.1_hydrostatic/ref4.1_hydrostatic.para", root_dir+"/power_law.para",
              {"sublimate dust": set_first_value("T"),
               "hydostatic equilibrium": set_first_value("F"),
               "Rin, edge, Rout": set_first_value("0.03")})
    with open(root_dir+"/Draine_Si_sUV.sub", "w") as f:
        f.write("# test sublimation law\n"
                "format_version = 1\n"
                "law = power_law\n"
                f"T0 = {T0}\n"
                f"rho0 = {rho0}\n"
                f"gamma = {gamma}\n")

    # the constant law is used when forced, even with a .sub file
    stdout = run_mcfost("power_law.para", "constant", "-constant_sublimation_temperature -disk_struct", cwd=root_dir)
    assert "Sublimation law from" not in stdout

    # +disk_struct writes the gas density on the grid moved to the sublimation radius
    stdout = run_mcfost("power_law.para", ".", "-no_diff_approx -no_SED +disk_struct", cwd=root_dir)
    assert "Sublimation law from Draine_Si_sUV.sub" in stdout
    assert "Dust sublimation converged" in stdout

    T, mask = read_sublimation(root_dir)
    sublimated = mask.any(axis=1)
    rho = fits.getdata(root_dir+"/data_disk/gas_density.fits.gz").ravel() # g/cm3
    assert rho.size == T.size
    T_sub = T0 * (np.maximum(rho, 1e-30) / rho0)**gamma
    assert sublimated.sum() > 100
    assert (T / T_sub)[~sublimated].max() < 1.1
    assert (T / T_sub)[sublimated].min() > 0.9
    assert T_sub[sublimated].max() > 1.3 * T_sub[sublimated].min()


def nre_absorbed_fractions(stdout):
    # fraction of the energy absorbed by non-equilibrium grains, first nRE pass of each
    # temperature calculation (the number of nRE passes per calculation varies)
    values = []
    for block in stdout.split("Computing temperature structure")[1:]:
        lines = [l for l in block.splitlines() if "Non equilibrium grains have absorbed" in l]
        if lines:
            values.append(float(lines[0].split()[-4]))
    return values


def check_hydrostatic_temperature_stable(root_dir, tolerance=0.05):
    T1 = fits.getdata(root_dir+"/data_th/Temperature_iter0001.fits.gz")
    T2 = fits.getdata(root_dir+"/data_th/Temperature_iter0002.fits.gz")
    mask = T1 > 2.0
    assert abs(np.median(T2[mask]/T1[mask]) - 1.0) < tolerance


def test_hydrostatic_nre():
    # Hydrostatic iterations with non-equilibrium grains (PAHs): the packet budget,
    # emissivities and equilibrium status modified during a temperature calculation are
    # restored before the next one, and the split between equilibrium and
    # non-equilibrium absorption is rebuilt with the new density. The energy absorbed
    # by the PAHs and the temperature must stay consistent between iterations.
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref4.1_PAH_hydrostatic"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/pah_hydro.para"
    make_para("test_data/ref4.1_PAH/ref4.1_PAH.para", para,
              {"hydostatic equilibrium": set_first_value("T")})

    stdout = run_mcfost(para, root_dir, "-n_iter_physics 3")
    fractions = nre_absorbed_fractions(stdout)
    assert len(fractions) == 3
    for f in fractions[1:]:
        assert abs(f/fractions[0] - 1.0) < 0.3
    check_hydrostatic_temperature_stable(root_dir)


def test_hydrostatic_nlte():
    # Hydrostatic iterations with nLTE grains (one temperature per grain size)
    if not compute_models:
        pytest.skip("Only run when computing models")
    root_dir = "ref4.1_nLTE_hydrostatic"
    clean_results(root_dir)
    os.makedirs(root_dir, exist_ok=True)
    para = root_dir+"/nlte_hydro.para"
    make_para("test_data/ref4.1_nLTE/ref4.1_nLTE.para", para,
              {"hydostatic equilibrium": set_first_value("T")})

    run_mcfost(para, root_dir, "-n_iter_physics 3")
    check_hydrostatic_temperature_stable(root_dir)


@pytest.mark.parametrize("grid", ["default", "separate"])
def test_sed_scattering_method1(grid):
    # SED with ray-tracing and the scattering method forced to 1 (Mueller matrices per grain,
    # chosen automatically for large grids, e.g. phantom dumps): the SED step switches to
    # method 2 (per cell). It crashed (issue #198, and with a separate SED wavelength grid),
    # then gave a wrong ray-traced scattered light (method 1 per-grain matrices normalised
    # to S11 = 1, SED wrong by a factor up to 50 in the mm). Compared with method 2.
    if not compute_models:
        pytest.skip("Only run when computing models")
    sed = {}
    for method in ("1", "2"):
        # own directory: no dust properties cached by other runs (_dust_prop_*.tmp)
        run_dir = "ref3.0_scatt_method"+method+"_"+grid
        clean_results(run_dir)
        os.makedirs(run_dir)
        edits = {"nbr_photons_eq_th": set_first_value("1.28e5"),
                 "n_rad (log": set_first_values("30 20 1 5"),
                 "0=auto, 1=grain prop": set_first_value(method)}
        if grid == "separate": # SED on the wavelength grid of IMLup.lambda
            edits["compute temperature?, compute sed?"] = set_first_values("T T F")
        make_para("test_data/ref3.0/ref3.0.para", run_dir+"/ref3.0.para", edits)
        run_mcfost("ref3.0.para", "results", cwd=run_dir, timeout=600)
        sed[method] = fits.getdata(run_dir+"/results/data_th/sed_rt.fits.gz")[0].astype(float) # Stokes I
    # Flux-weighted difference of the total SED: 2 % at 1.28e5 packets (seed noise),
    # 177 % with the wrong normalisation
    diff = np.abs(sed["1"] - sed["2"]).sum() / sed["2"].sum()
    assert diff < 0.15, f"SED method 1 vs 2: flux-weighted difference {100*diff:.1f} %"


@pytest.mark.parametrize("variant", ["mie", "method1", "hg"])
def test_sed_separate_grid_scattering(variant):
    # SED Monte Carlo without ray tracing on a separate wavelength grid (wavelength file) that
    # holds the same wavelengths as the default grid: the scattering data stored for a single
    # wavelength (p_lambda = 1) were only recomputed per wavelength with ray tracing, so every
    # wavelength scattered with the phase function of the last one (review A4: scattered /
    # direct starlight 21 % off); method 1 read ksca_CDF out of the single slot, HG used the g
    # of the first wavelength. Compared through the ratio of scattered to direct starlight,
    # which does not depend on the bin edges of the stellar spectrum (they differ between a
    # wavelength file and the default grid).
    if not compute_models:
        pytest.skip("Only run when computing models")
    n, lmin, lmax = 50, 0.1, 3000.0   # default grid of ref3.0.para
    d = np.exp(np.log(lmax / lmin) / n)
    lam = lmin * np.sqrt(d) * d ** np.arange(n)
    edits = {"nbr_photons_eq_th": set_first_value("1.28e5"), "nbr_photons_lambda": set_first_value("1.28e4"),
             "n_rad (log": set_first_values("30 20 1 5")}
    if variant == "method1":
        edits["0=auto, 1=grain prop"] = set_first_value("1")
    if variant == "hg":
        edits["1=Mie, 2=hg"] = set_first_value("2")
    ratio = {}
    for grid in ("default", "file"):
        run_dir = "ref3.0_sed_grid_" + variant + "_" + grid
        clean_results(run_dir)
        os.makedirs(run_dir)
        e = dict(edits)
        if grid == "file":
            np.savetxt(run_dir + "/same.lambda", lam, fmt="%.8e")
            e["compute temperature?, compute sed?"] = set_first_values("T T F")
            e["wavelength file"] = set_first_value("same.lambda")
        make_para("test_data/ref3.0/ref3.0.para", run_dir + "/ref3.0.para", e)
        run_mcfost("ref3.0.para", "results", "-no-rt", cwd=run_dir, timeout=600)
        sed = fits.getdata(run_dir + "/results/data_th/sed_mc.fits.gz")[:, 0].sum(axis=1).astype(float)
        ratio[grid] = sed[5, :18] / sed[4, :18]   # scattered / direct starlight, 0.1-2 um
    err = np.median(np.abs(ratio["file"] / ratio["default"] - 1))
    assert err < 0.05, f"scattered / direct starlight, wavelength file vs default grid: median difference {100*err:.1f} %"


def test_dust_prop_cache():
    # Dust properties cached in the working directory (_dust_prop_th.tmp) are reused by the next
    # run only if they were computed with the same settings: a run with another phase function
    # (HG vs Mie) reused them and stopped with the normalisation error or used wrong Mueller
    # matrices (review X110)
    if not compute_models:
        pytest.skip("Only run when computing models")
    run_dir = "ref3.0_dust_prop_cache"
    clean_results(run_dir)
    os.makedirs(run_dir)
    edits = {"nbr_photons_eq_th": set_first_value("1.28e4"), "n_rad (log": set_first_values("30 20 1 5")}
    make_para("test_data/ref3.0/ref3.0.para", run_dir + "/mie.para", edits)
    make_para("test_data/ref3.0/ref3.0.para", run_dir + "/hg.para", dict(edits, **{"1=Mie, 2=hg": set_first_value("2")}))
    out = {}
    for i, para in enumerate(("hg", "mie", "mie")):
        out[i] = run_mcfost(para + ".para", "r" + str(i), "-no_SED", cwd=run_dir, timeout=300)
    assert "Reading dust properties from previous run" not in out[1], "Mie run reused the HG dust properties"
    assert "Reading dust properties from previous run" in out[2], "identical run did not reuse the dust properties"


def dhs_edit(vmax):
    # ref3.0 grain line: Mie -> DHS with the given maximum vacuum fraction
    return {"Grain type (Mie or DHS)": lambda line: line.replace("  Mie  1 2  0.0  1.0  0.9", f"  DHS  1 2  0.0  1.0  {vmax}")}


def test_dhs_phase_function():
    # DHS grains: the hollow spheres of the distribution scatter incoherently. Their complex
    # amplitudes were added before forming the Mueller matrix (review B6 / MM1): the phase function
    # then integrated to 0.7-0.97 of the scattering cross section, instead of 1 (Mie, and DHS since
    # the fix) at the wavelengths where the 1 degree sampling resolves the diffraction peak.
    # Grains up to 10 um only: the default 1 mm grains take minutes per DHS run (timeout of the
    # serial debug builds), and the bug is largest for size parameters of a few to a few tens
    if not compute_models:
        pytest.skip("Only run when computing models")
    phase = {}
    for name, edits in (("mie", {}), ("dhs08", dhs_edit("0.8")), ("dhs001", dhs_edit("0.01"))):
        run_dir = "ref3.0_dhs_" + name
        clean_results(run_dir)
        os.makedirs(run_dir)
        make_para("test_data/ref3.0/ref3.0.para", run_dir + "/ref3.0.para",
                  dict(edits, **{"n_rad (log": set_first_values("30 20 1 5"),
                                 "amin, amax": set_first_values("0.03 10.0 3.5 20")}))
        run_mcfost("ref3.0.para", "results", "-dust_prop", cwd=run_dir, timeout=300)
        phase[name] = fits.getdata(run_dir + "/results/data_dust/phase_function.fits.gz").astype(float).T  # lambda, theta
        lam = fits.getdata(run_dir + "/results/data_dust/lambda.fits.gz")
    theta = np.radians(np.arange(phase["mie"].shape[1]))
    integral = {k: 2 * np.pi * (v * np.sin(theta)).sum(axis=1) for k, v in phase.items()}
    long = lam > 1   # diffraction peak resolved (amax = 10 um): DHS integral >= 0.997 (0.97 before the fix)
    assert np.all(abs(integral["mie"][long] - 1) < 0.01)
    assert np.all(abs(integral["dhs08"][long] - 1) < 0.01), f"DHS phase function integral {integral['dhs08'][long]}"
    # nearly solid hollow spheres: Mie
    assert np.median(abs(phase["dhs001"] / phase["mie"] - 1)) < 0.02


def test_dhs_polarisation():
    # DHS and coated grains: S22 and S44 were never set (left at 0), so the polarised transfer used
    # M(2,2) = M(4,4) = 0. Nearly solid hollow spheres must polarise as Mie spheres: polarised flux of
    # the 1 um image 10-14 % low before the fix, within 2 % after
    if not compute_models:
        pytest.skip("Only run when computing models")
    pol = {}
    for name, edits in (("mie", {}), ("dhs001", dhs_edit("0.01"))):
        run_dir = "ref3.0_dhs_pola_" + name
        clean_results(run_dir)
        os.makedirs(run_dir)
        make_para("test_data/ref3.0/ref3.0.para", run_dir + "/ref3.0.para",
                  dict(edits, **{"n_rad (log": set_first_values("30 20 1 5"),
                                 "nbr_photons_eq_th": set_first_value("1.28e5")}))
        run_mcfost("ref3.0.para", "results", "-no_SED -seed 1", cwd=run_dir, timeout=900)
        run_mcfost("ref3.0.para", "results", "-img 1.0 -seed 1", cwd=run_dir, timeout=900)
        rt = fits.getdata(run_dir + "/results/seed=1/data_1.0/RT.fits").astype(float)[:, 0]  # Stokes, incl, y, x
        pol[name] = np.sqrt(rt[1] ** 2 + rt[2] ** 2).sum(axis=(-1, -2)) / rt[0].sum(axis=(-1, -2))
    ok = pol["mie"] > 0.01   # inclined views, where the polarised flux is significant
    rel = pol["dhs001"][ok] / pol["mie"][ok] - 1
    assert np.all(abs(rel) < 0.05), f"polarised fraction DHS (vacuum 0.01) vs Mie: {rel}"


def read_optool_scatmat(path):
    # optool dustkapscatmat.dat: nlam, nang; lam, kabs, ksca, g; angles; F11 F12 F22 F33 F34 F44
    lines = [l for l in open(path) if not l.startswith("#") and l.strip()]
    nlam, nang = int(lines[1]), int(lines[2])
    tab = np.array([[float(x) for x in lines[3 + i].split()] for i in range(nlam)])
    ang = np.array([float(lines[3 + nlam + i]) for i in range(nang)])
    F = np.loadtxt(lines[3 + nlam + nang:]).reshape(nlam, nang, 6)
    return tab, ang, F


@pytest.mark.parametrize("grain", ["mie", "dhs"])
def test_dust_prop_vs_optool(grain):
    # Albedo, asymmetry parameter, phase function and polarisation of a single 1 um silicate grain
    # (Mie, and DHS with fmax = 0.8) against optool (reference and commands in
    # $MCFOST_UTILS/benchmarks/optools, see its README). Before the fix of review B6, mcfost added the
    # complex amplitudes of the hollow spheres: DHS g 0.97 instead of 0.88 at 0.71 um, phase function
    # 75-95 % off, P(90 deg) -0.98 instead of +0.40 at 1.3 um
    if not compute_models:
        pytest.skip("Only run when computing models")
    ref_dir = os.path.join(os.environ.get("MCFOST_UTILS", os.path.join("..", "utils")), "benchmarks", "optools")
    ref = os.path.join(ref_dir, {"mie": "mie_1um", "dhs": "dhs08_1um"}[grain], "dustkapscatmat.dat")
    if not os.path.isfile(ref):
        pytest.skip("optool reference not found in the MCFOST utils (benchmarks/optools)")
    tab, ang, F = read_optool_scatmat(ref)

    run_dir = "ref3.0_optool_" + grain
    clean_results(run_dir)
    os.makedirs(run_dir)
    edits = {"n_rad (log": set_first_values("30 20 1 5"), "amin, amax": set_first_values("1.0 1.0 3.5 1")}
    if grain == "dhs":
        edits.update(dhs_edit("0.8"))
    make_para("test_data/ref3.0/ref3.0.para", run_dir + "/ref3.0.para", edits)
    run_mcfost("ref3.0.para", "results", "-dust_prop", cwd=run_dir, timeout=300)
    d = run_dir + "/results/data_dust/"
    lam = fits.getdata(d + "lambda.fits.gz")
    albedo = fits.getdata(d + "albedo.fits.gz")
    S11 = fits.getdata(d + "phase_function.fits.gz").astype(float).T   # lambda, theta (integer degrees)
    P = fits.getdata(d + "polarizability.fits.gz").astype(float).T     # -S12/S11
    assert np.allclose(lam, tab[:, 0], rtol=1e-5)

    theta = np.arange(S11.shape[1]); rad = np.radians(theta); w = np.sin(rad)
    g = (S11 * w * np.cos(rad)).sum(1) / (S11 * w).sum(1)
    assert np.max(abs(albedo - tab[:, 2] / (tab[:, 1] + tab[:, 2]))) < 0.005
    assert np.max(abs(g - tab[:, 3])) < 0.01, f"g: {g} vs {tab[:, 3]}"
    for i in np.nonzero(lam > 0.35)[0]:   # size parameter <= 18: angular sampling adequate
        f11 = np.interp(theta, ang, F[i, :, 0])
        p_opt = -np.interp(theta, ang, F[i, :, 1]) / f11
        shape = (S11[i] / (S11[i] * w).sum()) / (f11 / (f11 * w).sum()) - 1
        assert np.median(abs(shape[theta >= 2])) < 0.03, f"phase function at {lam[i]:.3f} um"
        assert abs(P[i, 90] - p_opt[90]) < 0.03, f"P(90 deg) at {lam[i]:.3f} um: {P[i, 90]:.3f} vs {p_opt[90]:.3f}"
        if lam[i] > 0.7:                  # size parameter <= 9
            # weighted by the scattered intensity: the deep minima of the single-size Mie phase
            # function (1e-3 of the peak) are sampled differently by the two angle grids
            dp = abs(P[i] - p_opt)
            assert (dp * S11[i] * w).sum() / (S11[i] * w).sum() < 0.02, f"polarisation at {lam[i]:.3f} um"
            assert np.max(dp) < 0.1, f"polarisation at {lam[i]:.3f} um: max difference {np.max(dp):.3f}"
def test_gzip_option():
    # Images and line cubes are written uncompressed (.fits) by default, compressed (.fits.gz) with
    # -gzip: same data (gzip is serial and done in memory on close: 40-60 % of the line phase for
    # large cubes)
    if not compute_models:
        pytest.skip("Only run when computing models")
    run_dir = "ref3.0_gzip_option"
    clean_results(run_dir)
    os.makedirs(run_dir)
    make_para("test_data/ref3.0/ref3.0.para", run_dir + "/ref3.0.para",
              {"nbr_photons_eq_th": set_first_value("1.28e4"), "n_rad (log": set_first_values("30 20 1 5")})
    run_mcfost("ref3.0.para", "results", "-no_SED", cwd=run_dir, timeout=300)
    cube = {}
    for ext, opt in ((".fits", ""), (".fits.gz", "-gzip")):
        # 1 thread: the populations use random rays, identical runs only on one thread
        run_mcfost("ref3.0.para", "results", "-mol -no_T " + opt, cwd=run_dir, threads=1, timeout=300)
        files = os.listdir(run_dir + "/results/data_CO")
        assert "lines" + ext in files and ("lines.fits" if ext == ".fits.gz" else "lines.fits.gz") not in files
        cube[ext] = fits.getdata(run_dir + "/results/data_CO/lines" + ext)
        shutil.rmtree(run_dir + "/results/data_CO")
    assert np.array_equal(cube[".fits"], cube[".fits.gz"])
