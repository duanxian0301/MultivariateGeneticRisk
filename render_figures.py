from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    figures = root / "10_figure_generation"
    scripts = [figures / f"figure{i}.py" for i in range(2, 7)]
    scripts += [figures / f"supp_figure{i}.py" for i in range(1, 5)]
    scripts.append(figures / "score_and_disease" / "figure_7.py")
    for script in scripts:
        subprocess.run([sys.executable, str(script)], check=True, cwd=root)


if __name__ == "__main__":
    main()
