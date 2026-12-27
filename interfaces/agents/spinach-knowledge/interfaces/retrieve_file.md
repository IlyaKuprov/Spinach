# interfaces/retrieve_file.m

[MATLAB implementation](https://github.com/IlyaKuprov/Spinach/blob/main/interfaces/retrieve_file.m) · [Spinach Wiki page](https://spindynamics.org/wiki/index.php?title=retrieve_file.m)

## Interface

`file_path=retrieve_file(file_url,file_name,dest_dir)` downloads the URL to `fullfile(dest_dir,file_name)` and returns that destination path. Each input may be a character array or scalar string; after conversion, the URL must begin literally with `https://`, and `file_name` and `dest_dir` must be non-empty. No other filename or URL-content rule is imposed here.

If `dest_dir` is absent, the function calls `mkdir` before forming the path. The download is staged under the destination directory so a transfer error leaves an existing dataset intact. The path returned by MATLAB `websave`, including any automatically appended extension, is renamed atomically to the requested name. This requires Java and a filesystem supporting atomic moves. Errors propagate without a non-atomic fallback or retry.
