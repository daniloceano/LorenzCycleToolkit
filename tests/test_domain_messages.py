"""
Messages for invalid domains (stage 5, P4), through the real command line.

Each case runs ``lorenzcycletoolkit.py`` on ``samples/testdata_ERA5.nc`` (latitudes -45..-15, longitudes -65..-25,
0.25-degree grid) in a private working directory with the network blocked. A domain that cannot be used ends with
exit status 1 and a message that names what is wrong, never an internal error (IndexError, ``distances must
match``). Boxes that reach beyond the data only partly, and a box of two grid points, still run.
"""

from pathlib import Path

import pytest

from tests.test_cli_exit_status import cli

BOX = dict(min_lon='-60', max_lon='-30', min_lat='-42.5', max_lat='-17.5')


def box_file(**changes):
    values = dict(BOX, **changes)
    return ''.join(f'{key};{value}\n' for key, value in values.items() if value is not None)


def track_file(rows, extra=False):
    head = 'time;Lat;Lon' + (';length;width' if extra else '') + '\n'
    return head + ''.join(f'2005-08-09-{hour:02d}00;{lat};{lon}' + (f';{extra[0]};{extra[1]}' if extra else '') + '\n'
                          for hour, lat, lon in rows)


def run_fixed(lectk_workdir, **changes):
    lectk_workdir(namelist='namelist_ERA5')
    Path('inputs/box_limits').write_text(box_file(**changes))
    return cli('samples/testdata_ERA5.nc', '-f', '-r')


def run_track(lectk_workdir, rows, extra=False):
    lectk_workdir(namelist='namelist_ERA5')
    Path('inputs/track').write_text(track_file(rows, extra))
    return cli('samples/testdata_ERA5.nc', '-t', '-r')


def assert_clear_error(run, *expected):
    assert run.returncode == 1, run.stderr[-1500:]
    assert 'Traceback' in run.stderr  # exit status 1 with traceback, as before
    last = run.stderr.strip().splitlines()[-1]
    assert last.startswith('ValueError:'), last
    for text in expected:
        assert text in last, (text, last)


# ------------------------------------------------------------------ box_limits values (a)
def test_non_numeric_limit_names_key_value_and_file(lectk_workdir):
    run = run_fixed(lectk_workdir, min_lat='abc')
    assert_clear_error(run, 'min_lat', "'abc'", 'not a number', 'inputs/box_limits')


def test_empty_limit_names_key_and_file(lectk_workdir):
    run = run_fixed(lectk_workdir, min_lat='')
    assert_clear_error(run, 'min_lat', 'empty', 'inputs/box_limits')


# ------------------------------------------------------------------ order of latitudes (b)
def test_min_lat_above_max_lat_is_reported_before_the_cut(lectk_workdir):
    run = run_fixed(lectk_workdir, min_lat='-17.5', max_lat='-42.5')
    assert_clear_error(run, 'Invalid box_limits: min_lat (-17.5) > max_lat (-42.5)', 'inputs/box_limits')
    assert 'empty subset' not in run.stderr


# ------------------------------------------------------------------ fewer than 2 grid points (c)
@pytest.mark.parametrize('changes, points', [
    (dict(min_lat='10', max_lat='20'), '1 in latitude'),      # F3a: whole box north of the data
    (dict(min_lon='0', max_lon='10'), '1 grid point(s) in longitude'),  # F3b: whole box east of the data
    (dict(min_lat='-30', max_lat='-29.9'), '1 in latitude'),            # F5a
    (dict(min_lon='-50', max_lon='-49.9'), '1 grid point(s) in longitude'),  # F5b
])
def test_fixed_box_with_fewer_than_two_grid_points(lectk_workdir, changes, points):
    run = run_fixed(lectk_workdir, **changes)
    assert_clear_error(run, 'requested box', 'at least 2 of each are needed', 'lon=[-65, -25]', 'lat=[-45, -15]',
                       'grid step of 0.25 degrees', points)
    assert 'IndexError' not in run.stderr


def test_box_wholly_outside_says_so(lectk_workdir):
    run = run_fixed(lectk_workdir, min_lat='10', max_lat='20')
    assert_clear_error(run, 'does not overlap the data')


@pytest.mark.parametrize('rows', [
    [(0, 10, -45), (1, 10.5, -45), (2, 11, -45)],      # T1: positions north of the data
    [(0, -25, 0), (1, -25, 1), (2, -25, 2)],           # T2: positions east of the data
])
def test_track_outside_the_data(lectk_workdir, rows):
    run = run_track(lectk_workdir, rows)
    assert_clear_error(run, 'track mode', 'at least 2 of each are needed', 'lon=[-65, -25]', 'lat=[-45, -15]',
                       'does not overlap the data')
    assert 'distances must match' not in run.stderr


def test_track_box_of_one_time_step_with_fewer_than_two_points(lectk_workdir):
    run = run_track(lectk_workdir, [(0, -30, -45), (1, -30, -45), (2, -30, -45)], extra=(0.1, 0.1))
    assert_clear_error(run, 'track mode', 'at least 2 of each are needed', 'grid step of 0.25 degrees')


# ------------------------------------------------------------------ what keeps working
@pytest.mark.parametrize('changes, edge', [
    (dict(min_lat='-50'), 'south'),                     # F4a: partly outside, cut at the edge with a warning
    (dict(min_lon='-70'), 'west'),                      # F4b
])
def test_partly_outside_is_cut_with_a_warning(lectk_workdir, changes, edge):
    run = run_fixed(lectk_workdir, **changes)
    assert run.returncode == 0, run.stderr[-1500:]
    log = next(Path('LEC_Results/testdata_ERA5_fixed').glob('log.*')).read_text()
    assert 'Domain clipping' in log and edge in log


def test_two_grid_points_in_latitude_still_run(lectk_workdir):
    run = run_fixed(lectk_workdir, min_lat='-30', max_lat='-29.75')   # F5c
    assert run.returncode == 0, run.stderr[-1500:]


def test_track_box_larger_than_the_data_is_cut_with_a_warning(lectk_workdir):
    run = run_track(lectk_workdir, [(0, -40, -60), (1, -40, -60), (2, -40, -60)])   # T4
    assert run.returncode == 0, run.stderr[-1500:]
