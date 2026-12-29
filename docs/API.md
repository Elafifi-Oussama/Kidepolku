# Use Kidepolku from another program

`kidepolku api` reads one JSON object from its standard input and writes one JSON object
to its standard output. It opens no port, so it works the same on a laptop and inside a
batch job, and from any programming language.

```bash
echo '{"api": 1, "do": "about"}' | kidepolku api
```

| `do` | Extra fields | Answer |
| --- | --- | --- |
| `about` | | version, engines and the words of a study |
| `check` | `study` | `ok`, the issues, and every word with its default |
| `translate` | `study`, `engine` | native files, commands, and the native line of each word |
| `run` | `study`, `output` | the results of each engine, with units and errors |

- `study` is the text of a [study file](STUDY_FILES.md).
- `folder` is where the files named in the study are. `set` replaces words, for example
  `{"temperature": "90 K", "seed": "7"}`.
- A failure gives `{"api": 1, "error": "..."}`. The number after `api` changes only when
  an old program would no longer understand the answer.
- `run` starts engines on this computer. Do not connect it to requests from people you
  do not trust.

Article Check uses this interface to repeat the simulations of a paper.
