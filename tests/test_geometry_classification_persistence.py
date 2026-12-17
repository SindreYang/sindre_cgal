import hashlib

import numpy as np
import pytest

from sindre_cgal import geometry_classification as gc


@pytest.fixture
def trained():
    rng=np.random.default_rng(509)
    labels=np.repeat([5,21,107],96)
    x=np.vstack([rng.normal(center,.2,size=(96,2)) for center in (-4.,0.,4.)])
    forest=gc.GeometryRandomForest(x,labels,trees=9,max_depth=8)
    return forest,x


def test_original_prediction_and_restored_predictions_match_before_and_after_file_roundtrip(trained,tmp_path):
    forest,x=trained
    path=tmp_path/"features.etrf"
    path.write_bytes(forest.save_configuration())
    restored=gc.GeometryRandomForest.load_configuration(path.read_bytes(),trusted=True)
    probe=x[::15]
    np.testing.assert_array_equal(restored.get_classes(),[5,21,107])
    np.testing.assert_array_equal(restored.predict(probe),forest.predict(probe))
    np.testing.assert_array_equal(restored.predict_proba(probe),forest.predict_proba(probe))
    assert restored.predict_proba(np.empty((0,2))).shape==(0,3)


def test_only_explicit_trust_current_version_and_intact_envelope(trained):
    forest,_=trained
    data=forest.save_configuration()
    with pytest.raises(ValueError,match="trusted"):
        gc.GeometryRandomForest.load_configuration(data)
    with pytest.raises(TypeError,match="immutable"):
        gc.GeometryRandomForest.load_configuration(bytearray(data),trusted=True)
    with pytest.raises(ValueError,match="counts"):
        gc.GeometryRandomForest.load_configuration(data[:-1],trusted=True)
    with pytest.raises(ValueError,match="checksum"):
        gc.GeometryRandomForest.load_configuration(data[:-1]+bytes([data[-1]^1]),trusted=True)
    magic,version,abi,classes,n,digest=gc._FOREST_HEADER.unpack_from(data)
    different=gc._FOREST_HEADER.pack(magic,version-1,abi,classes,n,digest)+data[gc._FOREST_HEADER.size:]
    with pytest.raises(ValueError,match="format"):
        gc.GeometryRandomForest.load_configuration(different,trusted=True)


def test_forest_grammar_checked_even_after_envelope_integrity_passes(trained):
    forest,_=trained
    data=forest.save_configuration()
    magic,version,abi,classes,n,_=gc._FOREST_HEADER.unpack_from(data)
    head=gc._FOREST_HEADER.size
    # Only exercise the defensive preflight, never call the historical
    # native deserializer on an incomplete record.
    short_body=data[head:-1]
    missing=gc._FOREST_HEADER.pack(magic,version,abi,classes,n-1,hashlib.sha256(short_body).digest())+short_body
    with pytest.raises(ValueError,match="Truncated"):
        gc.GeometryRandomForest.load_configuration(missing,trusted=True)
    with_suffix=data[head:]+b"\0"
    trailing=gc._FOREST_HEADER.pack(magic,version,abi,classes,n+1,hashlib.sha256(with_suffix).digest())+with_suffix
    with pytest.raises(ValueError,match="Trailing"):
        gc.GeometryRandomForest.load_configuration(trailing,trusted=True)


def test_restoration_requires_actual_single_task_worker(trained):
    from sindre_cgal._geometry_classification import _predict_saved_configuration_worker

    forest,x=trained
    data=forest.save_configuration()
    with pytest.raises(RuntimeError,match="single-task worker"):
        gc._predict_saved_forest(data,x[:3],True)
    classes,raw=gc._split_saved_forest(data)
    with pytest.raises(RuntimeError,match="single-task worker"):
        _predict_saved_configuration_worker(raw,classes,x[:3],True)
    restored=gc.GeometryRandomForest.load_configuration(data,trusted=True)
    with pytest.raises(ValueError,match="shape"):
        restored.predict(x[:3,:1])
