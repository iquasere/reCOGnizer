"""Check Galaxy's actual remote-file selection against the wrapper runtime files."""
from pathlib import Path
from galaxy.tool_util.parser import get_tool_source


def main():
    root = Path(__file__).resolve().parents[1] / 'recognizer'
    declaration = get_tool_source(str(root / 'recognizer.xml')).parse_required_files()
    if declaration is None:
        raise SystemExit('Missing required_files declaration')
    selected = {Path(p).as_posix() for p in declaration.find_required_files(str(root))}
    required = {'run_recognizer.py', 'recognizer_offline.py', 'bundle.py'}
    required.update(p.relative_to(root).as_posix() for p in (root / 'recognizer_lib').rglob('*')
                    if p.is_file() and '__pycache__' not in p.parts and p.suffix != '.pyc')
    if 'recognizer_lib/common.py' not in required:
        raise SystemExit('recognizer_lib is missing')
    missing = required - selected
    if missing:
        raise SystemExit('Missing remote files: ' + ', '.join(sorted(missing)))
    print(f'All {len(required)} runtime files are declared for remote execution')


if __name__ == '__main__':
    main()