"""Public aggregate verification with no database or network calls."""
import subprocess,sys
from pathlib import Path
here=Path(__file__).resolve().parent

def main():
    scripts=['check_sds','results','adaptive','nested','relocation','lower','sequence']
    for script in scripts:
        args=['--deep'] if script=='results' and '--deep' in sys.argv else []
        if script=='relocation' and '--full' in sys.argv:args.append('--full')
        cmd=[sys.executable,'-B','-X','utf8',str(here/(script+'.py')),*args]
        subprocess.run(cmd,check=True,cwd=here.parents[1])
    print('PASS six scopes, 128 named profiles, 294 fixed parents, 24 movement optima and six common paths.')
    print('SDS metadata checked offline. Product identities and chemical truth are not verified by this code.')

if __name__=='__main__':main()
