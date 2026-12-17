"""Run the local finite checks, separately from the analytic arguments."""
from pathlib import Path
import subprocess
import sys
import os

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    root = Path(__file__).resolve().parent
    env = dict(os.environ, OMP_NUM_THREADS='1')
    for name in ('verify_boxes','verify_triangles','verify_diameter','verify_isodiametric','verify_widths','verify_ball_variation',
                 'verify_rays','verify_pointed','verify_dumbbells','verify_neck','verify_slab','verify_strip','verify_ellipse_forms','verify_ellipses',
                 'verify_ellipse_asymptotic','verify_ellipse_radial','verify_fan','verify_unconditional',
                 'verify_triangle_forms','verify_all_triangles','verify_moments','verify_assembly','verify_contacts','verify_central','verify_aspects',
                 'verify_support','verify_wide_gap','verify_polygons','verify_triads','verify_tangents','verify_fourth',
                 'verify_compact','verify_second','verify_sixth',
                 'verify_corners','verify_pressure','check_free','check_data'):
        print('Running', name, flush=True)
        subprocess.run([sys.executable, '-B', name+'.py'], cwd=root,env=env, check=True)
    print('All listed finite checks passed. No general analytic assertion is certified by this runner.')
