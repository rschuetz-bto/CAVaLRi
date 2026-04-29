#!/usr/bin/env python3
"""
submit_synapse.py
-----------------
Upload a CAGI7 submission file to Synapse and submit it to an evaluation queue.

Usage
-----
# Authenticate with token (recommended — set SYNAPSE_AUTH_TOKEN in environment):
export SYNAPSE_AUTH_TOKEN="your_personal_access_token"

python scripts/submit_synapse.py \
    --file      output/cagi7/submissions/cavalri_rgpcram_model1.tsv \
    --name      "CAVaLRi_RGP_CRAM_Model1" \
    --eval-id   9615505 \
    --team      "BillionToOne" \
    [--parent-id  syn51428327]     # Synapse folder to upload into

# Or pass credentials directly (less secure):
python scripts/submit_synapse.py \
    --file      output/cagi7/submissions/cavalri_rgpcram_model2.tsv \
    --name      "CAVaLRi_RGP_CRAM_Model2" \
    --eval-id   9615505 \
    --username  your@email.com \
    --password  yourpassword

Notes
-----
- Install synapseclient:  pip install synapseclient
- Synapse evaluation IDs are listed on the CAGI7 challenge page.
  For RGP-CRAM the evaluation ID is typically shown after you accept the challenge.
- The --parent-id is the Synapse project or folder to upload the file into.
  This is required; if you don't know it, navigate to your CAGI7 project on
  Synapse and copy the syn ID from the URL.
- After upload, the file is submitted to the evaluation queue referenced by
  --eval-id.  You can check submission status on the Synapse web interface.
"""

import argparse
import os
import sys


# --------------------------------------------------------------------------- #
#  Helpers                                                                      #
# --------------------------------------------------------------------------- #

def get_synapse_client(args):
    """Return an authenticated synapseclient.Synapse instance."""
    try:
        import synapseclient
    except ImportError:
        print("ERROR: synapseclient not installed.")
        print("Install it with:  pip install synapseclient")
        sys.exit(1)

    syn = synapseclient.Synapse()

    # Auth priority: env token > CLI token > username+password > .synapseConfig
    token = args.auth_token or os.environ.get('SYNAPSE_AUTH_TOKEN')
    if token:
        syn.login(authToken=token, silent=True)
    elif args.username and args.password:
        syn.login(email=args.username, password=args.password, silent=True)
    else:
        # Falls back to ~/.synapseConfig if present
        try:
            syn.login(silent=True)
        except Exception as e:
            print(f"ERROR: Could not authenticate with Synapse: {e}")
            print("")
            print("Provide credentials via one of:")
            print("  1. Environment variable:  export SYNAPSE_AUTH_TOKEN=<token>")
            print("  2. CLI flags:             --username / --password")
            print("  3. ~/.synapseConfig       (created by synapseclient.login)")
            sys.exit(1)

    print(f"Logged in as: {syn.credentials.username}")
    return syn


def upload_file(syn, file_path: str, parent_id: str, name: str) -> str:
    """
    Upload a file to Synapse.

    Returns the Synapse entity ID of the uploaded file.
    """
    import synapseclient

    print(f"Uploading: {file_path}")
    print(f"  → Synapse parent:  {parent_id}")

    entity = synapseclient.File(
        path=file_path,
        parent=parent_id,
        name=name,
    )
    entity = syn.store(entity)
    print(f"  → Uploaded:  {entity.id}  (version {entity.versionNumber})")
    return entity.id


def submit_to_evaluation(
    syn,
    entity_id: str,
    eval_id: str,
    name: str,
    team: str | None = None,
) -> str:
    """
    Submit an uploaded entity to a Synapse evaluation queue.

    Returns the submission ID.
    """
    print(f"Submitting  {entity_id}  to evaluation queue  {eval_id} ...")

    kwargs = dict(
        evaluation=eval_id,
        entity=entity_id,
        name=name,
    )
    if team:
        # Look up team object
        try:
            team_obj = syn.getTeam(team)
            kwargs['teamName'] = team_obj.name
        except Exception:
            # team might already be the numeric team id or a display name
            kwargs['teamName'] = team

    submission = syn.submit(**kwargs)
    print(f"  → Submission ID:   {submission.id}")
    print(f"  → Status:          {submission.status}")
    return submission.id


def check_status(syn, submission_id: str):
    """Poll and print the current submission status."""
    status = syn.getSubmissionStatus(submission_id)
    print(f"  Submission {submission_id}  status: {status.status}")
    return status


# --------------------------------------------------------------------------- #
#  Entry point                                                                  #
# --------------------------------------------------------------------------- #

def main():
    parser = argparse.ArgumentParser(
        description='Upload a CAGI7 submission file to Synapse and submit to evaluation'
    )

    # File to submit
    parser.add_argument(
        '--file', '-f', required=True,
        help='Path to the CAGI7 submission TSV file'
    )
    parser.add_argument(
        '--name', '-n',
        default='CAVaLRi_RGP_CRAM',
        help='Descriptive name for this submission (default: CAVaLRi_RGP_CRAM)'
    )

    # Synapse target
    parser.add_argument(
        '--eval-id', '-e', required=True,
        help='Synapse evaluation queue ID for the RGP-CRAM challenge'
    )
    parser.add_argument(
        '--parent-id', '-p',
        default=None,
        help='Synapse project or folder ID to upload the file into (e.g. syn51428327)'
    )

    # Authentication
    parser.add_argument('--auth-token', default=None,
                        help='Synapse personal access token (or set SYNAPSE_AUTH_TOKEN)')
    parser.add_argument('--username',   default=None, help='Synapse username / email')
    parser.add_argument('--password',   default=None, help='Synapse password')

    # Team
    parser.add_argument(
        '--team', default=None,
        help='Synapse team name or ID to associate with the submission'
    )

    # Options
    parser.add_argument(
        '--dry-run', action='store_true',
        help='Authenticate and validate file but do NOT upload or submit'
    )

    args = parser.parse_args()

    # Validate file
    if not os.path.exists(args.file):
        sys.exit(f'ERROR: submission file not found: {args.file}')

    file_size = os.path.getsize(args.file)
    line_count = sum(1 for _ in open(args.file))
    print(f"Submission file: {args.file}")
    print(f"  Size:  {file_size:,} bytes")
    print(f"  Lines: {line_count:,}")

    if args.dry_run:
        print("\n[dry-run] Authenticating with Synapse...")
        syn = get_synapse_client(args)
        print("[dry-run] Authentication OK. Exiting without uploading.")
        return

    # Authenticate
    syn = get_synapse_client(args)

    # Determine parent Synapse ID
    parent_id = args.parent_id
    if not parent_id:
        # Ask for it interactively if not provided
        print("")
        print("No --parent-id specified.")
        print("Navigate to your CAGI7 project on Synapse and copy the syn ID from the URL.")
        parent_id = input("Enter Synapse parent ID (e.g. syn51428327): ").strip()
        if not parent_id:
            sys.exit("ERROR: parent ID is required for upload")

    # Upload
    entity_id = upload_file(syn, args.file, parent_id, args.name)

    # Submit to evaluation
    submission_id = submit_to_evaluation(
        syn,
        entity_id=entity_id,
        eval_id=args.eval_id,
        name=args.name,
        team=args.team,
    )

    # Check initial status
    print("")
    check_status(syn, submission_id)

    print("")
    print("Done. Check submission status at:")
    print(f"  https://www.synapse.org/#!Synapse:{entity_id}")
    print(f"  https://www.synapse.org/#!Evaluation:0{args.eval_id}")


if __name__ == '__main__':
    main()
