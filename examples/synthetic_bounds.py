"""Small fixed synthetic example calling the original LP implementations."""
from pathlib import Path
import argparse
import json
import numpy as np
from incomplete_panel_cytometry._execution import external_output
from incomplete_panel_cytometry.bounds_v1.panel_bounds import Panel, query_bounds


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', required=True)
    args = parser.parse_args()
    output = external_output(args.output_dir, Path(__file__).resolve().parents[1])
    panels = [Panel.exact((0,), np.array([0.5, 0.5])), Panel.exact((1,), np.array([0.5, 0.5]))]
    compact = query_bounds(panels, (0, 1))
    full = query_bounds(panels, (0, 1), mode='full')
    assert compact['status'] == full['status'] == 'ok'
    for key in ['lower', 'upper']:
        assert abs(compact[key] - full[key]) <= 1e-10
    assert abs(compact['lower']) <= 1e-10 and abs(compact['upper'] - 0.5) <= 1e-10
    result = {'fixture': 'two_exact_binary_margins_one_half', 'lower': compact['lower'], 'upper': compact['upper'], 'full_state_parity': True, 'biological_data_used': False}
    (output / 'synthetic_bounds.json').write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8', newline='\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
