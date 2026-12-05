"""Copy an existing (v6+) Lyrebird metapackage and bundle a weebill two-stage
database into the copy, making it a v7 metapackage. This is what 'singlem metapackage
--weebill-db --weebill-c' records, without rebuilding the marker indices."""
import argparse
import json
import logging
import os
import shutil

WEEBILL_DBS_KEY = 'weebill_dbs'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-metapackage', required=True,
        help='metapackage directory, or a ZenodoBackpack (.zb) directory containing one')
    parser.add_argument('--weebill-db', required=True, help='.syl2db to bundle')
    parser.add_argument('--weebill-c', required=True, type=int, help='-c the database was built at')
    parser.add_argument('--output-metapackage', required=True)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s: %(message)s')

    input_metapackage = args.input_metapackage
    with open(os.path.join(input_metapackage, 'CONTENTS.json')) as f:
        contents = json.load(f)
    if 'zenodo_backpack_version' in contents:
        input_metapackage = os.path.join(input_metapackage, 'payload_directory')
        with open(os.path.join(input_metapackage, 'CONTENTS.json')) as f:
            contents = json.load(f)
    version = contents['singlem_metapackage_version']
    if version < 6:
        raise Exception("Expected a v6+ metapackage, found v{}".format(version))
    if not args.weebill_db.endswith('.syl2db'):
        raise Exception("Only weebill two-stage (.syl2db) databases can be bundled")
    if os.path.exists(args.output_metapackage):
        raise Exception("Output metapackage {} already exists".format(args.output_metapackage))

    logging.info("Copying {} to {} ..".format(input_metapackage, args.output_metapackage))
    shutil.copytree(input_metapackage, args.output_metapackage)
    db_name = os.path.basename(args.weebill_db)
    logging.info("Copying weebill database {} (c={}) ..".format(args.weebill_db, args.weebill_c))
    shutil.copy(args.weebill_db, os.path.join(args.output_metapackage, db_name))

    contents['singlem_metapackage_version'] = 7
    contents[WEEBILL_DBS_KEY] = [{'db': db_name, 'c': args.weebill_c}]
    with open(os.path.join(args.output_metapackage, 'CONTENTS.json'), 'w') as f:
        json.dump(contents, f)
    logging.info("Wrote v7 metapackage {}".format(args.output_metapackage))


if __name__ == '__main__':
    main()
