import asyncio
import os


async def run_cmd(cmd, cwd=None):
    """Execute a shell command asynchronously, returning (stdout, stderr, returncode)."""
    proc = await asyncio.create_subprocess_shell(
        cmd,
        stdout=asyncio.subprocess.PIPE,
        stderr=asyncio.subprocess.PIPE,
        cwd=cwd
    )
    stdout, stderr = await proc.communicate()
    return stdout.decode('utf-8'), stderr.decode('utf-8'), proc.returncode


def ensure_dirs(*dirs):
    """Create directories if they do not exist (race-safe)."""
    for d in dirs:
        os.makedirs(d, exist_ok=True)
