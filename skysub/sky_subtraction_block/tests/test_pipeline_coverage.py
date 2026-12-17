"""Median coefficients are the default; individual Sky fits are opt-in."""
from types import SimpleNamespace
import numpy as np
import pytest
from skysub.sky_subtraction_block import pipeline


def test_individual_unavailable_fit_is_recorded(monkeypatch):
    slit=np.array([('SkyE',36,1)],dtype=[('telescope','U8'),('fiberid','i4'),('spectrographid','i4')])
    model=SimpleNamespace(design_names=['lines','moon','zodi'])
    renderer=SimpleNamespace(model=lambda label:model,labels=['SkyE'],
        h={'MED_FIT_MASK':SimpleNamespace(data=np.zeros(8,bool)),'MED_COEF':SimpleNamespace(data=np.ones((1,3)))})
    work=dict(renderer=renderer,slit=slit,templates={'SkyE':object()},flux=np.ones((1,8)),
              ivar=np.ones((1,8)),mask=np.zeros((1,8),dtype='i4'),matrices={'SkyE':object()},fit_sky_fibers=True,
              category=np.array(['clean']),gaia_ratio=np.zeros(1),spline=np.zeros((2,8)))
    monkeypatch.setattr(pipeline,'_WORK',work)
    def unavailable(*args,**kwargs):raise ValueError('insufficient usable pixels')
    monkeypatch.setattr(pipeline,'individual_coefficients',unavailable)
    result=pipeline._fit_sky(0)
    assert not result['usable'] and result['fiberid']==36 and np.isnan(result['coef']).all()
    assert result['reason']=='insufficient usable pixels' and result['status']=='FiberFitUnavailable'


def test_default_uses_own_telescope_median_without_fitting(monkeypatch):
    from inspect import signature
    assert signature(pipeline.run).parameters['fit_sky_fibers'].default is False
    slit=np.array([('SkyE',36,1),('SkyW',38,1),('SkyE',40,1)],
        dtype=[('telescope','U8'),('fiberid','i4'),('spectrographid','i4')])
    coefficients=np.array([[10.,20.,30.],[1.,2.,3.],[4.,5.,6.]])
    renderer=SimpleNamespace(labels=['Sci','SkyW','SkyE'],h={'MED_COEF':SimpleNamespace(data=coefficients)})
    monkeypatch.setattr(pipeline,'_WORK',dict(renderer=renderer,slit=slit,fit_sky_fibers=False,
        category=np.array(['clean']*3),gaia_ratio=np.zeros(3),spline=np.zeros((2,8))))
    def forbidden(*args,**kwargs):raise AssertionError('Default must not fit individual Sky fibers')
    monkeypatch.setattr(pipeline,'individual_coefficients',forbidden)
    rows=[pipeline._fit_sky(i) for i in range(3)]
    for row,expected in zip(rows,[coefficients[2],coefficients[1],coefficients[2]]):
        np.testing.assert_array_equal(row['coef'],expected)
        assert row['usable'] and row['status']=='MedianCoefficients' and not row['star_coef'].any()
        assert not np.shares_memory(row['coef'],coefficients)


def test_block_preparation_disables_cframe_hash(tmp_path, monkeypatch):
    captured = {}
    class Prepared(BaseException):
        pass
    def prepare(*args, **kwargs):
        captured.update(kwargs)
        raise Prepared()
    monkeypatch.setattr(pipeline.common, 'run', prepare)
    with pytest.raises(Prepared):
        pipeline.run(tmp_path / 'lvmCFrame-00011017.fits', ensemble=tmp_path / 'model.pt',
                     output=tmp_path / 'lvmSFrame-skyml-block-00011017.fits')
    assert captured['hash_input'] is False


def test_sky_categories_follow_the_gaia_ratio_and_usable_arms():
    slit=np.array([('SkyE',1,0),('SkyE',2,0),('SkyE',3,0),('SkyE',4,0),('SkyW',5,0),('Sci',6,0),('SkyE',7,1)],
        dtype=[('telescope','U8'),('fiberid','i4'),('fibstatus','i4')])
    photometry=dict(ratio_gaia_to_lvm_flux_plus_sky_g=np.array([0.,.01,.05,.3,.05,.05,0.]),
        n_gaia_sources=np.array([0,1,1,1,1,1,0]),gaia_g_n_valid_sources=np.array([0,1,1,1,1,1,0]),
        lvm_flux_plus_sky_g=np.ones(7),lvm_flux_plus_sky_g_valid_fraction=np.ones(7))
    category=pipeline.sky_categories(slit,photometry,['SkyE'])
    assert list(category)==['clean','clean','contaminated','excluded','','','']


def test_contaminated_fit_keeps_continuum_and_recovers_a_nonnegative_star():
    from skysub.sky_subtraction_block.lsf import contaminated_coefficients,star_spline
    wave=np.linspace(3600,9800,2000);spline=star_spline(wave,500.)
    rng=np.random.default_rng(3);families=('oh','moon','zodi','diffuse','atom','orc','o2')
    matrices={k:rng.uniform(0,1,(n,len(wave))) for k,n in zip(families,(5,2,1,1,2,1,1))}
    bounds=np.cumsum([0]+[len(matrices[k]) for k in families])
    slices={k:slice(a,b) for k,a,b in zip(families,bounds[:-1],bounds[1:])}
    median=rng.uniform(.5,1,bounds[-1]);truth=median.copy();truth[slices['oh']]*=1.5
    star=np.r_[np.zeros(8),rng.uniform(.5,2,len(spline)-8)]
    flux=truth@np.vstack([matrices[k] for k in families])+star@spline
    def fit_design(design,y,ivar):
        from scipy.optimize import nnls
        coef=nnls(design.T,y)[0];return dict(status='Solved',coef=coef,reduced_chi2=0.)
    model=SimpleNamespace(_component_slices=lambda m:slices,_fit_design=fit_design)
    coef,star_coef,status,_=contaminated_coefficients(model,median,flux,np.ones(len(wave)),np.zeros(len(wave)),matrices,spline)
    for k in ('moon','zodi','diffuse'):np.testing.assert_array_equal(coef[slices[k]],median[slices[k]])
    np.testing.assert_allclose(coef[slices['oh']],truth[slices['oh']],rtol=1e-6)
    np.testing.assert_allclose(star_coef,star,atol=1e-6)
    assert (star_coef>=0).all() and (star_coef@spline>=-1e-12).all()


def test_fwhm_guard_replaces_only_a_deviating_fitted_block(monkeypatch):
    slit=np.array([('Sci',10,1,0),('SkyE',20,1,0),('Sci',700,2,0),('SkyW',710,2,0)],
        dtype=[('telescope','U8'),('fiberid','i4'),('spectrographid','i4'),('fibstatus','i4')])
    reference=SimpleNamespace(coefficients={c:np.full((3,2),1/3) for c in 'RZ'})
    blocks={(sp,ch):dict(coef=np.zeros((3,2,4)),qa=dict(adopted=True,status='Solved',fallback_reason='',chi2=1.,chi2_per_pixel=1.))
        for sp in (1,2) for ch in 'RZ'}
    ratio=np.ones((4,5));ratio[2,3]=1.6  # one Science pixel of SP2 is 60% wide
    monkeypatch.setattr(pipeline,'fwhm_ratios',lambda *args:{'R':ratio.copy(),'Z':np.ones((4,5))})
    pipeline.apply_fwhm_guard(blocks,None,reference,slit,np.arange(4),None,4)
    qa=blocks[(2,'R')]['qa']
    assert not qa['adopted'] and qa['fallback_reason']=='fwhm_guard' and qa['status']=='ReferenceFallback'
    np.testing.assert_array_equal(blocks[(2,'R')]['coef'],np.full((3,2,4),1/3))
    assert all(blocks[k]['qa']['adopted'] for k in [(1,'R'),(1,'Z'),(2,'Z')])
    np.testing.assert_allclose(qa['fwhm_guard_max_deviation'],.6)
    assert qa['fwhm_ratio_median_Sci']==1 and qa['fwhm_ratio_max_deviation_Sci']==pytest.approx(.6)
    assert np.isnan(qa['fwhm_ratio_median_SkyE'])
