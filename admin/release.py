#!/usr/bin/env python3

import datetime
import os
import re
import sys

import extern


def update_citation_cff(version, release_date, path):
    '''Set the version and date-released fields of CITATION.cff in place,
    leaving the rest of the file's formatting untouched.'''
    with open(path) as f:
        content = f.read()
    for field, value in [('version', version), ('date-released', release_date)]:
        content, count = re.subn(r'^{}:.*$'.format(field), '{}: {}'.format(field, value), content, flags=re.MULTILINE)
        if count != 1:
            raise Exception("Expected exactly one '{}:' line in {}, found {}".format(field, path, count))
    with open(path, 'w') as f:
        f.write(content)

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Please provide the version number as an argument e.g. 0.19.0")
        sys.exit(1)
    version = sys.argv[1]

    yes_no = input(
        "Did you run the non-CI tests first, to make sure everything is OK (y/n)? \n\nmqsub -t 8 --hours 6 -- pytest --run-expensive test/test_outside_ci.py\n\n"
    )
    if yes_no != "y":
        raise Exception("Please run the non-CI tests first")

    yes_no = input(
        "Did you update CHANGELOG.md?\n\n"
    )
    if yes_no != "y":
        raise Exception("Please update the CHANGELOG.md file")

    yes_no = input(
        "Did you check SKILL.md.in is up to date? (y/n)\n\n"
    )
    if yes_no != "y":
        raise Exception("Please check SKILL.md.in is up to date")

    print("version is {}".format(version))

    print("Building dependency definition files based on pixi.toml and pixi.lock") # TODO: Do we need to update pixi.lock first?
    extern.run('pixi run admin/build_dep_defs_from_pixi.py')
    # admin/requirements.txt is only tracked as a stub - committing the pinned
    # versions makes future `pixi update` runs unsolvable, because the pins
    # conflict with the fresh conda solve. CI regenerates the pinned file from
    # pixi.lock before building the wheel.
    extern.run('git checkout -- admin/requirements.txt')

    citation_path = os.path.join(os.path.dirname(__file__), '..', 'CITATION.cff')
    release_date = datetime.date.today().isoformat()
    print("Updating CITATION.cff to version {} released {}".format(version, release_date))
    update_citation_cff(version, release_date, citation_path)

    print("building docs")
    extern.run("pixi run python3 admin/build_docs.py --version {}".format(version))

    print(
        "Checking if repo is clean. If this fails it is probably because the docs or CITATION.cff have changed from the previous commands. If so, commit them (e.g. git commit -am 'docs for {}') and run this script again".format(version)
    )
    extern.run('if [[ $(git diff --shortstat 2> /dev/null | tail -n1) != "" ]]; then exit 1; fi')

    # No version file is committed - singlem/__init__.py reads the installed
    # package metadata, which setuptools_scm derives from the tag below.
    print("Tagging the release as v{}".format(version))
    extern.run('git tag v{}'.format(version))
    
    print("Now run 'git push && git push --tags' and GitHub actions will build and upload to PyPI".format(version))
    print('You have to run "pixi run bash ./build.sh" from the docker directory to build the docker image, once the tag is on GitHub')
    print("Once pushed to BioConda, also run https://github.com/wwood/singlem-installation to verify deployment and installation instructions")
