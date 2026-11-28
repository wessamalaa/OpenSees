"""Checks of the patched OpenSees build for the paper materials (Alos-Moya et al. 2014):
1. J2PlateFibre with the full EN 1993-1-2 / EN 1994-1-2 curve (ecFp, ecFy, ecFu): uniaxial stress at several strains
   at 600 C and at 20 C (Annex A strain hardening) against the closed-form EC curve.
2. Concrete04 setParameter (fc, epsc0, Ec0): PlateRebar layer compressed to the strain at peak -> stress = fc.
Run:  python check_paper_materials.py   (with the patched opensees on the path)."""
import math, sys
try:
    import opensees as ops
except ImportError:
    import openseespy.opensees as ops


def ec3_stress(eps, E, fp, fy, fu):
    """EN 1993-1-2 Fig. 3.1 with Annex A (engineering stress)."""
    ep, ey = fp / E, 0.02
    if eps <= ep: return E * eps
    if eps < ey:
        if fy <= fp: return fy
        c = (fy - fp) ** 2 / ((ey - ep) * E - 2 * (fy - fp))
        a = math.sqrt((ey - ep) * (ey - ep + c / E)); b = math.sqrt(c * (ey - ep) * E + c * c)
        return fp - c + (b / a) * math.sqrt(max(a * a - (ey - eps) ** 2, 0.0))
    if fu > fy and eps < 0.04: return 50 * (fu - fy) * eps - fu + 2 * fy
    return fu if fu > fy else fy


def plate(build):
    ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6); build()
    for i, (x, y) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))): ops.node(i + 1, float(x), float(y), 0.0)
    ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 1)
    ops.fix(1, 1, 1, 1, 1, 1, 1); ops.fix(4, 1, 0, 1, 1, 1, 1); ops.fix(2, 0, 1, 1, 1, 1, 1); ops.fix(3, 0, 0, 1, 1, 1, 1)
    ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0); ops.sp(3, 1, 1.0)
    ops.constraints('Penalty', 1e16, 1e16); ops.numberer('Plain'); ops.system('FullGeneral')
    ops.test('NormDispIncr', 1e-11, 50); ops.algorithm('Newton')


def stretch_to(eps_list, area):
    out, done = [], 0.0
    for e in eps_list:
        n = max(1, int(round(abs(e - done) / 2.5e-4)))
        ops.integrator('LoadControl', (e - done) / n); ops.analysis('Static')
        assert ops.analyze(n) == 0, 'analysis failed at strain %.4f' % e
        done = e; ops.reactions()
        out.append(-(ops.nodeReaction(1, 1) + ops.nodeReaction(4, 1)) / area)
    return out


ok = True
for T, E, fp, fy, fu in ((600, 6.51e10, 4.468e7, 1.1666e8, 1.1666e8), (20, 2.1e11, 2.4821e8, 2.4821e8, 3.1026e8),
                         (300, 1.68e11, 1.5215e8, 2.4821e8, 3.1026e8)):
    def build(E=E, fp=fp, fy=fy, fu=fu):
        ops.nDMaterial('J2PlateFibre', 1, E, 0.3, fy, 0.002 * E, 0.0, 0.0, fy)
        ops.section('LayeredShell', 1, 3, 1, 0.004, 1, 0.004, 1, 0.004)
    plate(build)
    for nm, v in (('ecFy', fy), ('ecFu', fu), ('ecFp', fp)): ops.setParameter('-val', v, '-ele', 1, nm)
    strains = [0.002, 0.005, 0.01, 0.02, 0.03, 0.05]
    got = stretch_to(strains, 0.012)
    for e, s in zip(strains, got):
        ref = ec3_stress(e, E, fp, fy, fu); err = s / ref - 1
        print('steel %4d C  strain %.3f  stress %7.2f MPa  EC curve %7.2f MPa  (%+.1f %%)' % (T, e, s / 1e6, ref / 1e6, 100 * err))
        ok &= abs(err) < 0.03
# concrete, slab layup of shell_model.py (x layer, y layer, shear layer; each 1/3 of the thickness with 3x stress):
# fc 15 MPa, eps_c1 0.004 (about 300 C), Ec0 = 1.5 fc / eps_c1 -> stress at -0.004 = -15 MPa (Popovics r = 3 = EC2)
def cbuild():
    ops.uniaxialMaterial('Concrete04', 1, -90e6, -0.0025, -0.02, 54e9, 8.1e6, 0.001, 0.1)
    ops.uniaxialMaterial('InitStrainMaterial', 2, 1, 0.0)
    ops.nDMaterial('PlateRebar', 3, 2, 0.0); ops.nDMaterial('PlateRebar', 4, 2, 90.0)
    ops.nDMaterial('ElasticOrthotropic', 5, 1e3, 1e3, 1e3, 0.0, 0.0, 0.0, 3e9, 3e9, 3e9); ops.nDMaterial('PlateFiber', 6, 5)
    ops.section('LayeredShell', 1, 3, 3, 0.1 / 3, 4, 0.1 / 3, 6, 0.1 / 3)
plate(cbuild)
for nm, v in (('fc', 3 * 15e6), ('epsc0', 0.004), ('epscu', 0.0275), ('Ec0', 3 * 1.5 * 15e6 / 0.004)):
    for f in ('1', '2'): ops.setParameter('-val', v, '-ele', 1, 'fiber', f, nm)
for g in ('Gxy', 'Gyz', 'Gzx'): ops.setParameter('-val', 3 * 2.0e9, '-ele', 1, 'fiber', '3', g)
s = stretch_to([-0.001, -0.002, -0.004], 0.1)
ref = [-15e6 * 3 * r / (2 + r ** 3) for r in (0.25, 0.5, 1.0)]
for e, a, b in zip((-0.001, -0.002, -0.004), s, ref):
    print('concrete strain %.4f  stress %7.3f MPa  EC2 curve %7.3f MPa  (%+.1f %%)' % (e, a / 1e6, b / 1e6, 100 * (a / b - 1)))
    ok &= abs(a / b - 1) < 0.02
# thermal strain through InitStrainMaterial: plate held in-plane, thermal strain 1e-4 -> stress = EC2 curve at -1e-4
ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6); cbuild()
for i, (x, y) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))): ops.node(i + 1, float(x), float(y), 0.0)
ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 1)
ops.fix(1, 1, 1, 1, 1, 1, 1)
for n in (2, 3, 4): ops.fix(n, 1, 1, 1, 1, 1, 0)
for nm, v in (('fc', 3 * 15e6), ('epsc0', 0.004), ('Ec0', 3 * 1.5 * 15e6 / 0.004)):
    for f in ('1', '2'): ops.setParameter('-val', v, '-ele', 1, 'fiber', f, nm)
for f in ('1', '2'): ops.setParameter('-val', -1e-4, '-ele', 1, 'fiber', f, 'epsInit')
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral'); ops.test('NormDispIncr', 1e-10, 10)
ops.algorithm('Newton'); ops.integrator('LoadControl', 0.0); ops.analysis('Static'); ops.analyze(1); ops.reactions()
s = (ops.nodeReaction(2, 1) + ops.nodeReaction(3, 1)) / 0.1
ref = -15e6 * 3 * 0.025 / (2 + 0.025 ** 3)
print('concrete held, thermal strain 1e-4: stress %.4f MPa, EC2 curve %.4f MPa' % (s / 1e6, ref / 1e6)); ok &= abs(s / ref - 1) < 0.02

# Recovery after a failed (diverged) step: ASDShellQ4 -corotational with its AGQI enhanced strains must restore the
# condensation matrices on revertToLastCommit (patch of 28 Nov 2026); before the patch every later step failed.
def recovers():
    ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6)
    ops.nDMaterial('J2PlateFibre', 1, 2.1e11, 0.3, 2.0e8, 5.0e9, 0.0)
    ops.section('LayeredShell', 1, 4, *([1, 0.0025] * 4))
    for i, (x, y) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))): ops.node(i + 1, float(x), float(y), 0.0)
    ops.element('ASDShellQ4', 1, 1, 2, 3, 4, 1, '-corotational')
    ops.fix(1, 1, 1, 1, 1, 1, 1); ops.fix(4, 1, 1, 1, 1, 1, 1)
    for n in (2, 3): ops.mass(n, 10.0, 10.0, 10.0, 0.0, 0.0, 0.0)
    ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, 0, 0, -1.0, 0, 0, 0); ops.load(3, 0, 0, -1.0, 0, 0, 0)
    ops.constraints('Plain'); ops.numberer('Plain'); ops.system('UmfPack'); ops.test('NormDispIncr', 1e-8, 20); ops.algorithm('Newton')
    ops.integrator('HHT', 0.8); ops.analysis('Transient'); ops.rayleigh(10.0, 0, 0, 0)
    a = ops.analyze(1, 1.0); ops.test('NormDispIncr', 1e-8, 2); b = ops.analyze(1, 3000.0)
    ops.test('NormDispIncr', 1e-8, 20); c = ops.analyze(1, 1.0); d = ops.analyze(1, 0.5)
    return a == 0 and b != 0 and c == 0 and d == 0
r = recovers(); print('shell recovers after a diverged step:', r); ok &= r
print('ALL CHECKS PASSED' if ok else 'CHECK FAILED'); sys.exit(0 if ok else 1)
