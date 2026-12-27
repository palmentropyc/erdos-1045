"""lim.py SECONDS cmd... : run with a time limit (macOS has no `timeout`)"""
import subprocess,sys
try: sys.exit(subprocess.run(sys.argv[2:],timeout=float(sys.argv[1])).returncode)
except subprocess.TimeoutExpired: print('TIMEOUT',' '.join(sys.argv[2:])); sys.exit(124)
