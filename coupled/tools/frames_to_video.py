"""Turn the PNG frames of render_frames.py into an MP4 (H.264) and, optionally, a GIF.

Needs imageio with the imageio-ffmpeg plugin (pip install imageio imageio-ffmpeg) for MP4, and Pillow for GIF.

usage:
  python coupled/tools/frames_to_video.py result/<run>/frames [--fps 10] [--gif-width 960] [--no-gif]
writes <frames>.mp4 and <frames>.gif next to the frame directory.
"""

import argparse
import glob
import os

import imageio.v2 as imageio
from PIL import Image


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("frames", help="directory with frame_XXXX.png")
    ap.add_argument("--fps", type=float, default=10.0)
    ap.add_argument("--hold", type=float, default=1.0, help="seconds to hold the last frame")
    ap.add_argument("--gif-width", type=int, default=960)
    ap.add_argument("--no-gif", action="store_true")
    a = ap.parse_args()

    files = sorted(glob.glob(os.path.join(a.frames, "frame_*.png")))
    if not files:
        raise SystemExit("no frame_*.png in " + a.frames)
    base = os.path.normpath(a.frames)
    hold = int(round(a.hold * a.fps))

    mp4 = base + ".mp4"
    with imageio.get_writer(mp4, fps=a.fps, codec="libx264", quality=8, pixelformat="yuv420p",
                            macro_block_size=2) as w:
        for f in files + [files[-1]] * hold:
            w.append_data(imageio.imread(f)[:, :, :3])
    print("%s (%d frames, %.1f s)" % (mp4, len(files) + hold, (len(files) + hold) / a.fps))

    if not a.no_gif:
        imgs = []
        for f in files:
            im = Image.open(f).convert("RGB")
            h = round(im.height * a.gif_width / im.width)
            imgs.append(im.resize((a.gif_width, h), Image.LANCZOS).quantize(colors=128, dither=Image.NONE))
        durations = [int(1000 / a.fps)] * (len(imgs) - 1) + [int(1000 / a.fps) + int(1000 * a.hold)]
        gif = base + ".gif"
        imgs[0].save(gif, save_all=True, append_images=imgs[1:], duration=durations, loop=0, optimize=True)
        print("%s (%.1f MB)" % (gif, os.path.getsize(gif) / 1e6))


if __name__ == "__main__":
    main()
