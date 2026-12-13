#!/usr/bin/env python3
"""Download and safely extract a molecular-library ZIP without loading it into RAM."""
import json
import shutil
import stat
import urllib.request
import zipfile
from pathlib import Path
from common import arguments, path, relative_path, write_json


def extract_archive(archive, directory):
    directory = Path(directory).resolve()
    directory.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive) as zipped:
        for member in zipped.infolist():
            name = member.filename
            if not member.flag_bits & 0x800:
                try:
                    name = name.encode('cp437').decode('gb18030')
                except (UnicodeEncodeError,UnicodeDecodeError):
                    pass
            target = (directory/name).resolve()
            if directory not in target.parents and target != directory:
                raise ValueError('Archive member escapes the extraction directory')
            if stat.S_ISLNK(member.external_attr >> 16):
                raise ValueError('Symlink archive members are not supported')
            if member.is_dir():
                target.mkdir(parents=True, exist_ok=True)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                with zipped.open(member) as source, target.open('wb') as dest:
                    shutil.copyfileobj(source, dest, length=1024*1024)


def main():
    cfg = arguments(__doc__)['library']
    archive, folder = path(cfg['archive']), path(cfg['extract_dir'])
    archive.parent.mkdir(parents=True, exist_ok=True)
    if not archive.exists():
        temporary = archive.with_suffix(archive.suffix+'.part')
        request = urllib.request.Request(cfg['url'], headers={'User-Agent':'SICBC-screening/1.0'})
        with urllib.request.urlopen(request, timeout=120) as source, temporary.open('wb') as dest:
            shutil.copyfileobj(source, dest, length=1024*1024)
        if not zipfile.is_zipfile(temporary):
            raise ValueError('Downloaded file is not a ZIP archive; check the URL')
        temporary.replace(archive)
    marker = folder/'.extracted.json'
    stamp = {'archive_size': archive.stat().st_size, 'archive_mtime_ns': archive.stat().st_mtime_ns}
    if marker.exists() and json.loads(marker.read_text()) == stamp:
        print('Library archive is already extracted')
        return
    extract_archive(archive, folder)
    write_json(marker, stamp)
    print(f'Library extracted to {relative_path(folder)}')


if __name__ == '__main__':
    main()
