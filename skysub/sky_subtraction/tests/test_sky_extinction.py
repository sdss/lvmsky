"""SkyE/SkyW rows of a CFrame in the extinction convention of the trained models (``io.sky_row_factors``)."""

import logging
from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from skysub.medians_computation.src.lvm_medians import stack
from skysub.sky_subtraction import io, product

AIRMASS = dict(SCIAM=1.50, SKYEAM=1.10, SKYWAM=1.90)


def _cframe(tmp_path, drpver='1.3.2', **header):
    wave = np.linspace(3600.0, 9800.0, 32)
    flux = np.full((3, wave.size), 2e-14, dtype='f4')
    first = fits.PrimaryHDU()
    first.header.update(EXPOSURE=7, DRPVER=drpver, **(AIRMASS | header))
    image = fits.ImageHDU(flux, name='FLUX')
    image.header['BUNIT'] = 'erg / (Angstrom s cm2)'
    slit = Table(dict(fiberid=[1, 2, 3], telescope=['Sci', 'SkyE ', 'SkyW']))
    path = tmp_path / 'lvmCFrame-00000007.fits'
    hdus = [first, image, fits.ImageHDU(np.full_like(flux, 4e28), name='IVAR')]
    hdus += [fits.ImageHDU(np.zeros(flux.shape, 'u1'), name='MASK'), fits.ImageHDU(wave, name='WAVE')]
    hdus += [fits.ImageHDU(np.ones_like(flux), name='LSF'), fits.BinTableHDU(slit, name='SLITMAP')]
    fits.HDUList(hdus).writeto(path)
    return path, wave


def _curve(wave):
    table = np.loadtxt(str(stack.files(stack.__package__).joinpath('data/lco_extinction.txt')))
    return np.interp(wave, table[:, 0], table[:, 1])


def test_own_convention_moves_only_the_sky_rows_to_their_own_airmass(tmp_path):
    path, wave = _cframe(tmp_path)
    drp, own = io.read_cframe(path), io.read_cframe(path, 'own')
    k = _curve(wave)
    np.testing.assert_array_equal(own.flux[0], drp.flux[0])
    np.testing.assert_array_equal(own.ivar[0], drp.ivar[0])
    for row, key in ((1, 'SKYEAM'), (2, 'SKYWAM')):
        factor = 10 ** (0.4 * k * (AIRMASS[key] - AIRMASS['SCIAM']))
        np.testing.assert_allclose(own.flux[row] / drp.flux[row], factor, rtol=1e-6)
        np.testing.assert_allclose(own.ivar[row] / drp.ivar[row], factor**-2, rtol=1e-6)
    assert own.flux[1, 0] < drp.flux[1, 0] < own.flux[2, 0]  # SkyE above, SkyW below the Science telescope
    for name in ('wave', 'mask', 'lsf'):
        np.testing.assert_array_equal(getattr(own, name), getattr(drp, name))


def test_fixed_drp_version_is_left_as_it_is_and_an_unlisted_one_warns(tmp_path, monkeypatch, caplog):
    path, _ = _cframe(tmp_path, drpver='9.9.9')
    with caplog.at_level(logging.WARNING, logger=io.LOG.name):
        corrected = io.read_cframe(path, 'own')
    assert 'not verified' in caplog.text and corrected.flux[2, 0] > 2e-14
    monkeypatch.setattr(stack, 'DRP_SKY_AIRMASS_FIXED', frozenset({'9.9.9'}))
    monkeypatch.setattr(io, 'DRP_SKY_AIRMASS_FIXED', frozenset({'9.9.9'}))
    np.testing.assert_array_equal(io.read_cframe(path, 'own').flux, io.read_cframe(path).flux)


def test_invalid_airmass_or_convention_stops_the_exposure(tmp_path):
    path, _ = _cframe(tmp_path, SKYWAM=0.0)
    with pytest.raises(ValueError, match='own airmass'):
        io.read_cframe(path, 'own')
    with pytest.raises(ValueError, match="'drp' or 'own'"):
        io.read_cframe(path, 'OWN')
    io.read_cframe(path)  # the DRP convention needs no airmass


@pytest.mark.parametrize('convention', ['drp', 'own'])
def test_product_rows_are_the_rows_the_pipeline_read(tmp_path, monkeypatch, convention):
    path, _ = _cframe(tmp_path)
    frame = io.read_cframe(path, convention)
    sky = np.zeros(frame.flux.shape, 'f4')
    sky[2] = 5e-15
    inputs = SimpleNamespace(
        sky=sky, rows=np.empty(0, int), arm_rows=np.array([2]), adopted=[], arm_states=[None], sky_extinction=convention
    )
    monkeypatch.setattr(product, 'fwhm_grid', lambda state, grid: np.ones_like(grid))
    hdus, _ = product._frame_hdus(path, inputs)
    assert hdus[0].header['SKYEXT'] == convention.upper()
    np.testing.assert_allclose(hdus['FLUX'].data[:2], frame.flux[:2], rtol=1e-6)
    np.testing.assert_allclose(hdus['FLUX'].data[2], frame.flux[2] - sky[2], rtol=1e-6)
    np.testing.assert_allclose(hdus['IVAR'].data, frame.ivar, rtol=1e-6)
