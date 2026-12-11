import hashlib
import pytest
from plantvirome.fingerprint import canonical_digest, fingerprint, inventory


def test_fast(tmp_path):
    p=tmp_path/'f';p.write_bytes(b'abc')
    r=fingerprint(p);assert r['size_bytes']==3 and 'sha256' not in r and r['state']=='present'


def test_sha(tmp_path):
    p=tmp_path/'f';p.write_bytes(b'abc')
    assert fingerprint(p,'sha256')['sha256']==hashlib.sha256(b'abc').hexdigest()
    p.write_bytes(b'abd');assert fingerprint(p,'sha256')['sha256']!=hashlib.sha256(b'abc').hexdigest()


def test_none(tmp_path):
    p=tmp_path/'f';p.touch();assert 'size_bytes' not in fingerprint(p,'none')


def test_missing(tmp_path):
    assert fingerprint(tmp_path/'absent')['state']=='missing'


def test_bad_mode(tmp_path):
    with pytest.raises(ValueError):fingerprint(tmp_path,'bad')


def test_directory(tmp_path):
    (tmp_path/'b').touch();(tmp_path/'a').touch();assert [r['path'].split('/')[-1] for r in inventory(tmp_path)]==['a','b']


def test_directory_symlink(tmp_path):
    (tmp_path/'loop').symlink_to(tmp_path,target_is_directory=True)
    assert inventory(tmp_path)[0]['state']=='directory_symlink_not_traversed'


def test_canonical():
    assert canonical_digest({'a':1,'b':2})==canonical_digest({'b':2,'a':1})
    assert canonical_digest({'a':1})!=canonical_digest({'a':2})
