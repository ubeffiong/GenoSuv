"""One error type for problems a person can fix (bad input, wrong path): the command line prints its message as one line, no traceback.

It subclasses ValueError, so code that already catches ValueError keeps working. Anything that is NOT a UserError is treated as a bug and keeps
its traceback, so real faults are never hidden behind a friendly sentence.
"""


class UserError(ValueError):
    """The message must say what is wrong and what to do about it."""
