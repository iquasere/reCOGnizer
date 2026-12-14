"""Create disposable flat recipe copies with real-bundle Galaxy integration cases."""
import argparse
import json
from pathlib import Path
import shutil
import xml.etree.ElementTree as ET
from bundle import sha256, validate

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bundle',type=Path,required=True)
    p.add_argument('--archive',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--fasta',type=Path,required=True,help='Known COG-positive control')
    p.add_argument('--databases',default='COG',help='Comma-separated families to test')
    p.add_argument('--expected-accession',default='COG',help='Expected annotation text')
    a=p.parse_args()
    root=Path(__file__).resolve().parents[1]
    manifest=validate(a.bundle,hashes=True,probe=True)
    if a.output.exists():
        raise ValueError('Choose a new integration-test directory')
    a.output.mkdir(parents=True)
    for name in ('recognizer','data_manager_recognizer'):
        shutil.copytree(root/name,a.output/name,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    dm=a.output/'data_manager_recognizer'
    for name in ('install','register'):
        path=dm/f'data_manager/{name}.xml'
        tree=ET.parse(path)
        tests=tree.getroot().find('tests')
        case=ET.SubElement(tests,'test')
        params=({'source|kind':'server','source|archive_path':str(a.archive.resolve()),'sha256':sha256(a.archive)}
                if name=='install' else {'bundle_path':str(a.bundle.resolve())})
        for key,value in params.items():
            ET.SubElement(case,'param',name=key,value=value)
        out=ET.SubElement(case,'output',name='out_file')
        contents=ET.SubElement(out,'assert_contents')
        ET.SubElement(contents,'has_text',text=manifest['id'])
        ET.SubElement(contents,'has_text',text='recognizer_resources')
        # ElementTree escapes CDATA, which is equivalent XML character data.
        tree.write(path,encoding='unicode')
    tool=a.output/'recognizer'
    row=f"test-reference\t{manifest['name']}\t{a.bundle.resolve()}\n"
    (tool/'test-data/recognizer_resources.loc').write_text(row)
    shutil.copyfile(a.fasta,tool/'test-data/positive.fasta')
    tree=ET.parse(tool/'recognizer.xml')
    tests=ET.Element('tests')
    case=ET.SubElement(tests,'test')
    for key,value in {'input':'positive.fasta','reference':'test-reference','databases':a.databases}.items():
        ET.SubElement(case,'param',name=key,value=value)
    output=ET.SubElement(case,'output',name='annotations')
    contents=ET.SubElement(output,'assert_contents')
    ET.SubElement(contents,'has_text',text='qseqid')
    ET.SubElement(contents,'has_text',text=a.expected_accession)
    prov=ET.SubElement(case,'output',name='provenance')
    ET.SubElement(ET.SubElement(prov,'assert_contents'),'has_text',text='1.13.0+galaxy0')
    toolroot=tree.getroot()
    existing=toolroot.find('tests')
    if existing is not None:
        toolroot.remove(existing)
    toolroot.insert(list(toolroot).index(toolroot.find('help')),tests)
    tree.write(tool/'recognizer.xml',encoding='unicode')
    print(f'Integration test repositories: {a.output.resolve()}')

if __name__=='__main__':
    main()
